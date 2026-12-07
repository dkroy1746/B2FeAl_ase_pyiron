"""
Al/Fe vacancy formation energy in B2-FeAl: pyiron_workflow (flowrep style) + GPAW via ASE.
Every step is a node. 
_make_calculator is a plain function.
"""
import flowrep as fr
import pyiron_workflow as pwf


def _make_calculator(kmesh, xc, cutoff, width, txt, conv):
    """Settings in one place so relaxations are identical."""
    from gpaw import GPAW, PW, MixerSum
    return GPAW(
        mode=PW(cutoff), xc=xc,
        kpts={"size": (kmesh, kmesh, kmesh), "gamma": False},                    # Monkhorst-Pack
        occupations={"name": "methfessel-paxton", "width": width, "order": 0},   # Gaussian
        spinpol=True, nbands="120%",
        #mixer=MixerSum(beta=0.05, nmaxold=5, weight=50.0),
        convergence={"energy": conv}, txt=txt,
    )


# ------------------------------------------------------------ structure nodes
@fr.atomic
def supercell_kmesh(repeat):
    """Paper's meshes: 12 / 8 / 6 for repeat 2 / 3 / 4 (16 / 54 / 128 atoms)."""
    kmesh = max(1, round(24 / repeat))
    return kmesh


@fr.atomic
def build_pure_b2(a_b2, repeat):
    """B2-FeAl (CsCl) supercell, FM start on Fe (2.0 uB)."""
    from ase.build import bulk
    atoms = bulk("FeAl", crystalstructure="cesiumchloride", a=a_b2, cubic=True).repeat(repeat)
    atoms.set_initial_magnetic_moments(
        [2.0 if s == "Fe" else 0.0 for s in atoms.get_chemical_symbols()]
    )
    structure = atoms
    return structure


@fr.atomic
def build_fe_bcc(a_fe):
    """bcc Fe, 1-atom primitive cell, FM start (2.5 uB)."""
    from ase.build import bulk
    atoms = bulk("Fe", "bcc", a=a_fe)
    atoms.set_initial_magnetic_moments([2.5])
    structure = atoms
    return structure


@fr.atomic
def build_al_fcc(a_al):
    """fcc Al, 1-atom primitive cell, zero starting moment (stays non-magnetic)."""
    from ase.build import bulk
    atoms = bulk("Al", "fcc", a=a_al)
    atoms.set_initial_magnetic_moments([0.0])
    structure = atoms
    return structure


@fr.atomic
def make_vacancy(structure, element):
    """Remove one `element` atom from the RELAXED pure cell (sites of a sublattice are equivalent)."""
    atoms = structure.copy()
    index = [a.index for a in atoms if a.symbol == element][0]
    del atoms[index]
    atoms.set_initial_magnetic_moments(
        [2.0 if s == "Fe" else 0.0 for s in atoms.get_chemical_symbols()]
    )
    defect_structure = atoms
    return defect_structure


# ------------------------------------------------------------ GPAW nodes
@fr.atomic
def gpaw_relax(structure, kmesh, xc, cutoff, width):
    """Relax positions + cell (ISIF 3 equivalent). Files are named after the chemical formula."""
    from ase.io import write
    from ase.optimize import BFGS
    try:
        from ase.filters import FrechetCellFilter as CellFilter
    except ImportError:                                   # older ASE
        from ase.constraints import ExpCellFilter as CellFilter

    tag = structure.get_chemical_formula()                # e.g. Al8Fe8, Al7Fe8, Fe, Al
    atoms = structure.copy()
    atoms.calc = _make_calculator(kmesh, xc, cutoff, width, f"{tag}.txt", 1e-6)
    converged = bool(BFGS(CellFilter(atoms), trajectory=f"{tag}.traj",
                          logfile=f"{tag}_opt.log").run(fmax=0.01, steps=200))
    relaxed_structure = atoms.copy()                      # no calculator attached
    write(f"{tag}_relaxed.vasp", relaxed_structure, format="vasp", direct=True, sort=True)
    energy = atoms.get_potential_energy()                 # sigma -> 0 energy, eV
    moment = float(atoms.get_magnetic_moment())
    return energy, moment, relaxed_structure, converged


@fr.atomic
def gpaw_static(structure, kmesh, xc, cutoff, width):
    """Fresh static SCF on the given structure (new calculator, tighter convergence)."""
    tag = structure.get_chemical_formula()
    atoms = structure.copy()
    atoms.calc = _make_calculator(kmesh, xc, cutoff, width, f"{tag}_static.txt", 1e-7)
    energy = atoms.get_potential_energy()                 # sigma -> 0 energy, eV
    moment = float(atoms.get_magnetic_moment())
    return energy, moment


# ------------------------------------------------------------ thermodynamics nodes
@fr.atomic
def formation_enthalpy(e_pure_cell, pure_structure, e_fe, e_al):
    """E_AB per f.u. and H_f = E_AB - E_Fe - E_Al (paper, FM: -0.662 eV per f.u.)."""
    import warnings
    n_fu = len(pure_structure) // 2
    e_ab = e_pure_cell / n_fu
    h_f = e_ab - e_fe - e_al
    if abs(h_f - (-0.662)) > 0.1:
        warnings.warn(f"H_f = {h_f:.3f} eV differs from the paper (-0.662 eV) by more than 0.1 eV")
    return e_ab, n_fu, h_f


@fr.atomic
def select_delta_mu_al(h_f, condition):
    """Fe-rich: dmu_Al = H_f (mu_Fe = 0).  Al-rich: dmu_Al = 0."""
    if condition == "Fe-rich":
        delta_mu_al = h_f
    elif condition == "Al-rich":
        delta_mu_al = 0.0
    else:
        raise ValueError("condition must be 'Fe-rich' or 'Al-rich'")
    return delta_mu_al


@fr.atomic
def vacancy_formation_energy(e_def, e_ab, n_fu, e_fe, e_al, h_f, delta_mu_al, element):
    """E_f = E_def + mu_X - N*E_AB ; mu_Al = E_Al + dmu_Al ; mu_Fe = E_Fe + (H_f - dmu_Al)."""
    if element == "Al":
        mu = e_al + delta_mu_al
    elif element == "Fe":
        mu = e_fe + (h_f - delta_mu_al)
    else:
        raise ValueError("element must be 'Al' or 'Fe'")
    e_formation = e_def + mu - n_fu * e_ab
    return e_formation


# ------------------------------------------------------------ the workflow
@fr.workflow
def b2feal_vacancy(a_b2, a_fe, a_al, repeat, kmesh_fe, kmesh_al,
                   xc, cutoff, width, condition, vacancy_element):
    """Vacancy formation energy in B2-FeAl: build -> relax -> static for four branches, then merge."""
    kmesh = supercell_kmesh(repeat)

    # Branch 1: pure B2-FeAl
    b2_initial = build_pure_b2(a_b2, repeat)
    e_pure_cell, b2_moment, b2_relaxed, b2_converged = gpaw_relax(b2_initial, kmesh, xc, cutoff, width)

    # Branch 2: bcc Fe
    fe_initial = build_fe_bcc(a_fe)
    e_fe, fe_moment, fe_relaxed, fe_converged = gpaw_relax(fe_initial, kmesh_fe, xc, cutoff, width)

    # Branch 3: fcc Al
    al_initial = build_al_fcc(a_al)
    e_al, al_moment, al_relaxed, al_converged = gpaw_relax(al_initial, kmesh_al, xc, cutoff, width)

    # Branch 4: defect cell built from the relaxed pure cell
    vac_initial = make_vacancy(b2_relaxed, vacancy_element)
    e_def, def_moment, vac_relaxed, def_converged = gpaw_relax(vac_initial, kmesh, xc, cutoff, width)

    # Merge: H_f check -> dmu_Al -> formation energy
    e_ab, n_fu, h_f = formation_enthalpy(e_pure_cell, b2_relaxed, e_fe, e_al)
    delta_mu_al = select_delta_mu_al(h_f, condition)
    e_formation = vacancy_formation_energy(e_def, e_ab, n_fu, e_fe, e_al, h_f, delta_mu_al, vacancy_element)

    return (e_formation, h_f, delta_mu_al, e_pure_cell, e_fe, e_al, e_def,
            b2_converged, fe_converged, al_converged, def_converged,
            b2_moment, fe_moment, al_moment, def_moment)


if __name__ == "__main__":
    run = pwf.node(b2feal_vacancy).run(
        a_b2=2.874, a_fe=2.86, a_al=4.046,
        repeat=2,                       # 2 -> 16 atoms
        kmesh_fe=34, kmesh_al=30,       # same k-spacing as 12x12x12 on the 16-atom cell
        xc="PBE", cutoff=420.0, width=0.15,
        condition="Fe-rich",            # or "Al-rich"
        vacancy_element="Al",
    )
    out = run.outputs
    print("status :", run.status)
    print(f"E_pure(cell) = {out.e_pure_cell:.6f} eV   converged={out.b2_converged}  moment={out.b2_moment:.3f}")
    print(f"E_Fe(bcc)    = {out.e_fe:.6f} eV   converged={out.fe_converged}  moment={out.fe_moment:.3f}  (paper 2.20)")
    print(f"E_Al(fcc)    = {out.e_al:.6f} eV   converged={out.al_converged}")
    print(f"E_defect     = {out.e_def:.6f} eV   converged={out.def_converged}  moment={out.def_moment:.3f}")
    print(f"H_f          = {out.h_f:.4f} eV/f.u.   (paper: -0.662)")
    print(f"dmu_Al       = {out.delta_mu_al:.4f} eV")
    print(f"E_f          = {out.e_formation:.4f} eV")
