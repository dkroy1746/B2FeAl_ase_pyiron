# B2FeAl_ase_pyiron

Vacancy formation energy in B2-FeAl from DFT (GPAW), built as a
[`pyiron_workflow`](https://github.com/pyiron/pyiron_workflow) graph
([`flowrep`](https://github.com/pyiron/flowrep) style) with ASE for structures and optimisation.
The settings follow the computational details of

> H. İ. Sözen, E. Mendive-Tapia, T. Hickel, J. Neugebauer,
> *Ab initio investigations of point and complex defect structures in B2-FeAl*,
> Phys. Rev. Materials **6**, 023603 (2022), doi:10.1103/PhysRevMaterials.6.023603

The defect formation energy is calculated as a function of the Al chemical potential, and the
workflow returns it at the Fe-rich or Al-rich limit.

## Workflow

```
build B2-FeAl ──► relax ──────────────────────┬──► make vacancy ──► relax (defect cell) ─┐
build bcc Fe  ──► relax ──────────────────────┤                                          │
build fcc Al  ──► relax ──────────────────────┴──► H_f ──► dmu_Al (Fe-/Al-rich) ─────────┴─► E_f
```

| Branch | Cell | Magnetism | k-mesh |
|---|---|---|---|
| Pure B2-FeAl | `repeat`×`repeat`×`repeat` cubic supercell (`repeat=2` → 16 atoms) | FM start, 2.0 µB on Fe | 12 / 8 / 6 for repeat 2 / 3 / 4 |
| bcc Fe | 1-atom primitive | FM start, 2.5 µB | `kmesh_fe` (34) |
| fcc Al | 1-atom primitive | non-magnetic (0 µB start) | `kmesh_al` (30) |
| Defect | relaxed pure cell with one `vacancy_element` atom removed | FM start on Fe | same as pure cell |

The Fe and Al meshes are chosen to match the k-spacing of the 12×12×12 mesh on the 16-atom cell.

Every step is an `@fr.atomic` node, and `b2feal_vacancy` is the `@fr.workflow` that connects them.
`_make_calculator` is the only plain helper: it keeps the GPAW settings in one place, so all
relaxations use identical physics.

## Method

For a vacancy of species X in a supercell with N formula units:

```
E_f(dmu_Al) = E_def + mu_X - N * E_AB
mu_Al = E_Al(fcc) + dmu_Al
mu_Fe = E_Fe(bcc) + (H_f - dmu_Al)
H_f   = E_AB - E_Fe(bcc) - E_Al(fcc)          # per formula unit
```

- `E_def`: energy of the relaxed defect cell. `E_AB`: energy per formula unit of the relaxed perfect cell.
- Allowed window: `H_f <= dmu_Al <= 0`.
- `condition="Fe-rich"` uses `dmu_Al = H_f` (B2 in equilibrium with bcc Fe).
- `condition="Al-rich"` uses `dmu_Al = 0` (B2 in equilibrium with fcc Al).
- A warning is raised if `H_f` differs from the paper's −0.662 eV by more than 0.1 eV.

### Calculation settings (from the paper where stated)

| Setting | Value | Source |
|---|---|---|
| Functional | PBE (`xc`) | paper |
| Basis | plane waves, cutoff 420 eV (`cutoff`) | paper |
| Smearing | Methfessel-Paxton order 0 (= Gaussian), width 0.15 eV (`width`) | width from paper, type is my choice |
| k-points | Monkhorst-Pack, not Gamma-centred | paper (mesh sizes) |
| Spin | spin-polarised, FM start | paper |
| Relaxation | BFGS with `FrechetCellFilter`: positions + cell (ISIF 3 equivalent), `fmax=0.01` eV/Å, max 200 steps | not stated in the paper |
| SCF convergence | `energy: 1e-6` eV/electron | paper quotes 1 meV/atom |
| Mixer | GPAW default | |

The paper's PAW datasets (VASP) and GPAW's differ, so expect the numbers to agree to tens of meV, not exactly.


## Usage

The workflow is run from the `__main__` block of `b2feal_workflow.py`. Use an empty working
directory: GPAW and ASE write many files named after the chemical formula, and a second run
overwrites them.

Inputs:

| Input | Meaning | Default in script |
|---|---|---|
| `a_b2`, `a_fe`, `a_al` | starting lattice constants (Å) | 2.874, 2.86, 4.046 |
| `repeat` | supercell repeats of the B2 cubic cell | 2 (16 atoms) |
| `kmesh_fe`, `kmesh_al` | k-mesh for the bcc Fe / fcc Al references | 34, 30 |
| `xc`, `cutoff`, `width` | functional, cutoff (eV), smearing width (eV) | PBE, 420.0, 0.15 |
| `condition` | `"Fe-rich"` or `"Al-rich"` | `"Fe-rich"` |
| `vacancy_element` | `"Al"` or `"Fe"` | `"Al"` |

Outputs (`run.outputs`): `e_formation`, `h_f`, `delta_mu_al`, `e_pure_cell`, `e_fe`, `e_al`,
`e_def`, the four `*_converged` flags and the four `*_moment` values.

To draw the graph:

```python
node = pwf.node(b2feal_vacancy)
node.draw().render("b2feal_workflow", format="png", cleanup=True)
```

### Files written (example: 16-atom Al vacancy)

| File | Content |
|---|---|
| `Al8Fe8.*` | pure B2 cell: `.txt` (GPAW log), `.traj`, `_opt.log`, `_relaxed.vasp` |
| `Fe.*`, `Al.*` | bcc Fe and fcc Al references |
| `Al7Fe8.*` | Al-vacancy cell |

The `_relaxed.vasp` files are POSCARs and open directly in VESTA.


