# Cell optimization in AMDKIIT: plan

Branch `feature/cell_opt`, for a version after 2.0.4. New input: `TASK: CELL_OPTIMIZATION`.

## 1. Status

The modules exist, compile and carry their equations, arguments and call sites as comments. **They contain
no working code yet.** Every routine stops with "is not implemented yet", and nothing in the program calls
them, so existing tasks are unchanged. Stages 1 to 7 (section 9) fill them in.

## 2. Algorithm

| Choice | Decision | Reason |
|---|---|---|
| Stress | Analytic, one routine per energy term | One evaluation per geometry. Finite differences need 12 more energies and serve only as the test |
| Plane waves during a step | Miller indices fixed | The stress is then the exact derivative of the energy, so energy and gradient agree [1, 3] |
| Plane waves at convergence | New basis at the input cutoff, then continue | Removes the error from the fixed basis (Pulay stress) |
| Variables | Atoms and cell together, scaled as in Gubler et al. [5] | Long, flat and large cells stay well conditioned |
| Minimizer | Stabilized quasi-Newton, SQNM [5, 6] | Tolerates SCF noise, no line search, one SCF per step |
| Exact exchange | Full pair sum once per geometry, ACE inside the SCF | The ACE operator does not contain the data needed for the stress |

**Evidence for the minimizer.** In [5], average iterations fell from 14.7 to 11.7 (diamond, 8 atoms), 53.8 to
30.7 (long Si cell) and 139.8 to 61.4 (formaldehyde) against Quantum ESPRESSO. Against VASP the result was
mixed: diamond needed 12.2 instead of 10.0, formaldehyde 95.7 instead of 580.2. These are the authors' own tests.

**Considered and not chosen**

- *Existing `lbfgs.f`*: its line search costs extra SCF cycles and it is sensitive to noise in the forces.
- *Preconditioned L-BFGS* [7]: good for large systems. It can be added later behind the same interface.
- *Optimizer designed by an AI agent* [8] (2026 preprint): claims about 3 times fewer force calls than L-BFGS.
  Too new to build on, and I found no variable-cell test in the parts I read.
- *Benchmark of optimizers for crystals* [9] (2026): only the abstract was accessible. It says that the choice
  of optimizer matters. **Read the full paper before stage 5.**
- *Hybrid stress with localized orbitals or density fitting* [10, 11]: made for thousands of atoms, and a new
  exchange code. The pair sum used here is exact for the present exchange energy.

## 3. Program flow

```
main
 └─ cell_optimize                          src/opt/cell_opt.f90
     basis loop (at most MAX_BASIS)
      ├─ step loop (at most MAX_STEPS)
      │   ├─ electronic_step               existing: Gamma/k, CG/Davidson, energy and forces
      │   ├─ stress_total                  src/stress/stress.f90
      │   ├─ converged? forces, stress, SCF
      │   ├─ sqnm_step                     src/opt/sqnm.f90
      │   ├─ cell_apply                    src/cell/cell_update.f90
      │   └─ restart_write_cell, write_cell_trajectory
      └─ cell_basis_rebuild                finished if its first point is already converged
```

A step with an unconverged SCF never counts as converged (`scf_converged`, as in the geometry optimization).

## 4. Modules

| File | Contents |
|---|---|
| `src/core/cell_opt_types.f90` | Input values, stress tensor and its parts, `want_stress` |
| `src/cell/cell_update.f90` | `cell_apply` (small step), `cell_basis_rebuild` (new plane waves) |
| `src/stress/stress.f90` | `stress_total`, `stress_print`, `stress_guard`: the only stress module used elsewhere |
| `src/stress/stress_gspace.f90` | Kinetic, Hartree, Ewald, local pseudopotential |
| `src/stress/stress_nonlocal.f90` | Nonlocal pseudopotential, KB and UPF, Gamma and k |
| `src/stress/stress_xc.f90` | LDA/GGA, open shell, core correction |
| `src/stress/stress_hfx.f90` | Exact exchange, Gamma and k |
| `src/stress/stress_check.f90` | Finite-difference test of each part |
| `src/opt/sqnm.f90` | Minimizer, independent of atoms and cells |
| `src/opt/cell_opt.f90` | Driver, change of variables, constraints |
| `src/io/restart_cell.f90` | Cell restart file, extended XYZ trajectory |

### Changes in existing files (line numbers of commit 1edfbf0; none made yet)

| Place | Change |
|---|---|
| `main.f90:34-44` | Branch `CELL_OPTIMIZATION` → `cell_optimize`; then `stress_run_check` |
| `io/yamlread.f90:75, 202, 267, 538` | Accept the task, read `OPTIMIZATION: CELL`, restart |
| `opt/do_opt.f90:202` , `opt/wfn_opt_k.f90:226`, `electronic/scf_davidson.f90:193, 250`, `electronic/scf_davidson_k.f90:341`, `core/scf_status.f90:26` | Calculate forces for the new task. One logical `task_needs_forces` replaces the repeated string tests |
| `init_module.f90`, before line 77 and at 314 | `restart_read_cell`, before the plane waves are chosen |
| `cell/apply_pbc.f90` | General wrapping in crystal coordinates for a changing cell |
| `electronic/exp_igr.f90`, `nlcc.f90`, `ions/pseudopotential*.f90`, `spline*.f90` | Keep the radial tables, extend them by `basis_margin`, return the derivative, accept unsorted `hg` |
| `electronic/xc.f90:5` (`cal_vpot_ex`) | Add up the gradient stress if `want_stress` |
| `electronic/total_energy.f90:1565, 1640, 1677`, `hfx_k.f90:53, 349` | Public reset of the kernels; add up X_q(G) if `want_stress` |
| `core/timers.f90` | Timers for stress and cell update |

## 5. Stress terms

Strain: r → (1+ε) r at fixed plane-wave coefficients. Orbitals stay orthonormal, so no overlap term appears.
The equations are in the module headers.

| Term | Extra cost | Note |
|---|---|---|
| Kinetic, Hartree, Ewald, local | Negligible | Includes the strain of the Gaussian ion charges |
| Nonlocal | About 6 projections | Same routine for all angular momenta in `compute_yL` |
| LDA/GGA | Negligible | GGA term as in [2]; uses the same density smoothing as the energy |
| Core correction | One FFT | Uses the derivative of the core form factor |
| Exact exchange | One full exchange evaluation | Includes the strain of the G=0 correction |

I checked two formulas numerically in a stand-alone script on a general triclinic cell: Hartree with Gaussian
ions, and the G=0 exchange correction for one q point. They agree with finite differences to about 1e-9. The
other terms are derived but not yet checked.

### Coverage

| Supported | Stops with a message |
|---|---|
| KB `.psp`, UPF, with and without core correction | Charged cells (energy depends on the volume through the background) |
| LDA, GGA, global hybrids (for example PBE0) | Meta-GGA |
| Closed and open shell, Gamma and k points, CG and Davidson, ACE | Range-separated hybrids such as HSE: the program has only the full Coulomb kernel |

## 6. Risks found in the code

1. **Old data after a cell change.** The exchange kernels are built once and kept. Without a reset the run
   would continue with the kernel of the old cell and give no error.
2. **Radial tables end at the cutoff.** In a shrinking cell |G|² passes the end. `spline_inter` then leaves
   values unset. The tables get a margin, and the basis is rebuilt when it is used up.
3. **`spline_inter` needs sorted `hg`.** A sheared cell breaks the order.
4. **`a_lattice` is the length of a_1 and also the unit of G.** It stays frozen as a unit.
5. **SCF accuracy.** Stress is more sensitive than energy. Use `GRAD_CUTOFF` 1e-6 or smaller.

### Existing bugs, fixed on branch `fix/pbc-and-open-shell-scale`

| Bug | Test | Result |
|---|---|---|
| `apply_pbc` case 8 (orthorhombic) uses `a*b/2` instead of `b/2` | H2 with one atom moved by 4 lattice vectors | Energy -1.3038 instead of -1.1294 Ha. Correct for a move by 1 vector, and for the cubic cell |
| `cal_vpot_ex`, open shell: the potential lacks `scale(ir)` | H2 singlet, `SCALE_EXCHANGE: 0.5` | -0.8186 Ha open shell, -0.8281 Ha closed shell. Equal with scale 1 |

This branch needs both fixes before stage 1. Merge `main` into it after the release of 2.0.4.

## 7. Input

```yaml
TASK: CELL_OPTIMIZATION
OPTIMIZATION:
  CELL:
    CELL_DOF: ALL            # ALL | VOLUME | SHAPE | AXES
    PRESSURE: 0.0            # GPa
    MAX_STEPS: 100
    FORCE_CUTOFF: 3.0e-4     # Ha/bohr
    STRESS_CUTOFF: 0.05      # GPa
    MAX_BASIS: 5
    PULAY_CORRECTION: false  # estimated correction, saves basis rebuilds
OUTPUT:
  STRESS: true               # stress at the end of any other task
```

The defaults are proposals, to be adjusted with the tests of stage 5.

## 8. Tests

| Test | Pass |
|---|---|
| Each stress part against central differences (`AMDKIIT_STRESS_CHECK`) | 1e-6 relative, or 1e-8 Ha |
| Total stress against dE/dε with a converged SCF | 0.01 GPa |
| 1, 2 and 4 ranks, `MPI_GROUPS` 1 and 2 | Same stress to 1e-9 Ha/bohr³ |
| k mesh against the equivalent supercell | 0.01 GPa |
| Si and diamond, against the minimum of an E(V) curve | Lattice constant within 0.1 % |
| Start from a sheared, a compressed and an expanded cell | Same final cell |
| Restart in the middle | Same path as without the stop |
| Existing suite | 111/111 |

Systems: Si (KB and UPF), a UPF case with core correction, H2O, O2 triplet, Si with PBE0, with and without ACE.

## 9. Stages

Each stage ends with its tests and can be merged alone.

1. `cell_apply`, the table and spline changes, general `apply_pbc`, kernel resets. Test: energy after
   `cell_apply` equals that of a fresh run with the same plane waves.
2. Stress for LDA at Gamma: kinetic, Hartree, Ewald, local, nonlocal KB and UPF; `stress_check`.
3. GGA, open shell, core correction, k points.
4. Exact exchange at Gamma and k, ACE.
5. `sqnm`, `cell_optimize`, input, output.
6. `cell_basis_rebuild`, Pulay correction, restart.
7. Regression cases, manual, changelog.

Stage 2 to 4 already give a useful feature: the stress of any finished SCF.

## 10. References

1. Nielsen, Martin, Phys. Rev. B 32, 3780 (1985), [doi](https://doi.org/10.1103/PhysRevB.32.3780): stress theorem
2. Dal Corso, Resta, Phys. Rev. B 50, 4327 (1994), [doi](https://doi.org/10.1103/PhysRevB.50.4327): GGA stress
3. Bernasconi et al., J. Phys. Chem. Solids 56, 501 (1995), [doi](https://doi.org/10.1016/0022-3697(94)00228-2): constant pressure with plane waves
4. Pfrommer et al., J. Comput. Phys. 131, 233 (1997), [doi](https://doi.org/10.1006/jcph.1996.5612): quasi-Newton for crystals
5. Gubler et al., J. Comput. Phys. X 17, 100131 (2023), [doi](https://doi.org/10.1016/j.jcpx.2023.100131), [arXiv](https://arxiv.org/abs/2206.07339)
6. Schaefer et al., J. Chem. Phys. 142, 034112 (2015), [doi](https://doi.org/10.1063/1.4905665): SQNM
7. Packwood et al., J. Chem. Phys. 144, 164109 (2016), [doi](https://doi.org/10.1063/1.4947024)
8. Autonomous Optimization of Numerical Algorithms by an AI Agent, [arXiv 2611.13143](https://arxiv.org/abs/2611.13143)
9. Greten et al., J. Chem. Phys. 165, 064106 (2026), [doi](https://doi.org/10.1063/5.0326585)
10. Ko et al., [arXiv 2011.07209](https://arxiv.org/abs/2011.07209): exchange stress with localized orbitals
11. Lin et al., J. Chem. Theory Comput. 21, 3394 (2025), [arXiv](https://arxiv.org/abs/2412.11081)

References 1 to 4, 6 and 11 were checked for their bibliographic data, not read in full. The √N in the scaling of the lattice
variables follows from the N^(1/3) curvature given in [5]; compare it with the printed equation 15 in stage 5.
