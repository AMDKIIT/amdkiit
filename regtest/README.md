# AMDKIIT quick regression suite

A fast check that a build of AMDKIIT runs correctly across most of its features.
Every case runs for a few steps only:

| Task | Limit |
|---|---|
| Wavefunction optimization (CG) | 2 steps (`OPTIMIZATION.WAVEFUNCTION.MAX_STEPS: 2`) |
| Davidson SCF | 2 SCF iterations (`SCF_MAX: 2`) |
| Geometry optimization | 1 geometry step |
| Cell optimization | 1 cell step, after a converged SCF. The cases named below run to convergence |
| Molecular dynamics (BOMD, MTS) | 2 MD steps |
| Band structure and DOS (`TASK: BANDS`) | none: a small SCF is converged first |

Except for `bands_*`, `dos_*` and the cell cases, the results are therefore **not converged and not physically meaningful**.
A cell case converges the SCF, because the optimizer stops on an unconverged SCF, and then takes one cell step.
`si_cell_relax`, `si_cell_axes`, `si_cell_shape` and `si_cell_restart` run until the cell has converged (about 20 to 60 s each).
The suite checks that each run finishes, prints finite energies, and, with
`--compare`, reproduces the total energy, forces, MD energies, band energies
and densities of states stored in `reference.json`.

## Running

Build `amdkiit2.x` first (see [INSTALL.md](../INSTALL.md)). From the top-level
directory:

```bash
# Full suite, compared against the reference (4 runs at a time)
python3 regtest/run_regtest.py --exe build/src/amdkiit2.x \
    --compare regtest/reference.json -j 4

# A few cases only, single rank
python3 regtest/run_regtest.py --exe build/src/amdkiit2.x \
    --compare regtest/reference.json --only h2o_lda_sp si_lda_sp --max-np 1
```

Useful options:

| Option | Meaning |
|---|---|
| `--only CASE ...` | Run only these cases |
| `--max-np N` | Skip runs with more than N MPI ranks |
| `-j N` | Start N runs at the same time |
| `--mpirun "..."` | MPI launcher, e.g. `"mpirun --oversubscribe"` or `"srun"` |
| `--etol`, `--ftol` | Energy (Ha, default 1e-6) and force (Ha/bohr, default 1e-5) tolerances |
| `--record FILE` | Write the results as a new reference |

Each run executes in `regtest/_runs/<case>_np<N>_g<G>/` (ignored by git), so
the full input and output of a failing run can be inspected there. The
driver exits with status 1 if any run fails. It needs Python 3 only.

## Contents

| Path | Contents |
|---|---|
| `cases/<name>/` | `input.yaml` and the coordinate file of each case |
| `pp/` | Pseudopotentials, copied into every run directory |
| `matrix.json` | The runs: case, number of MPI ranks, `MPI_GROUPS` |
| `reference.json` | Recorded results for every run |

Every case runs on 1 MPI rank. A selection also runs on 2 ranks, and with
`MPI_GROUPS: 2`, to exercise the parallel code paths.

An input that must be refused has `"stops"` in `matrix.json`, with the expected
message. The run passes if it stops with an error, prints that message and prints
no energy. It has no reference entry.

A run may set its own energy and force tolerance with `"etol"` and `"ftol"` in
`matrix.json`, and a line that its output must contain with `"expect"`. The
open-shell cases `ch_pbe_bomd` and `ch_pbe_mts` use 1e-2 Ha and
`n1_tih4_triplet` uses 2e-2 Ha: after only two steps from the starting guess,
their energies depend on the LibXC and BLAS versions and on the number of BLAS
threads, by up to 1.3e-2 Ha. All other runs use the default 1e-6 Ha.

## Case groups

| Prefix | What it exercises |
|---|---|
| `h2o_*`, `si_*`, `ch4_*`, `tih4_*` | Γ point: LDA/GGA, Davidson and CG, geometry optimization, CPMD and UPF pseudopotentials |
| `h_*`, `h2_*`, `h2o_pbe0_*` | Closed- and open-shell PBE0, with and without ACE |
| `ch_pbe_*` | Born–Oppenheimer and multiple-time-step MD |
| `k1_*`, `k2_*` | k-point meshes and lists, folding, KB and UPF projectors |
| `k3*_*`, `k4g_*` | The k-point path at Γ, folded cells (Si, hexagonal, BCC), Davidson at k |
| `k5*_*` | Open-shell O₂ with k points |
| `k6*_*` | PBE0 with k points, MPI groups |
| `k8_*` | MD, time reversal, k pools and PBE0 with k meshes |
| `bands_*` | Band energies at fixed density: *k* path with *k* pools (Si), open shell (O₂) |
| `dos_*` | Density of states: H₂O (two species, the lighter one first), open shell O₂ with *k* pools |
| `tisih6_*`, `sih6_*` | Three species: UPF, and two species with an odd number of electrons |
| `xc_stop_*` | Functionals that are not available: the run must stop with a message |
| `n1_*` | Nonlinear core correction (UPF) |
| `si_cell_*`, `h2o_cell_*`, `o2_cell_*` | Cell optimization: Si (KB, UPF with core correction, PBE0, ACE, $k$), water, O$_2$ triplet |
| `si_cell_relax`, `_axes`, `_shape`, `_restart`, `_maxbasis` | Converged cell optimization with $k$ points: all variables, `AXES` and `SHAPE` under pressure on a skewed cell, restart on two groups with the Pulay correction; stop at `MAX_BASIS` under high pressure (Γ) |
| `si_lda_stress` | Stress printed at the end of a single-point run |

## Adding a case

1. Create `cases/<name>/` with `input.yaml` and the coordinate file. Put new
   pseudopotentials in `pp/`.
2. Keep it short: use the step limits above.
3. Add the run(s) to `matrix.json`.
   A `TASK: BANDS` case also has `input_scf.yaml`, which runs first in the same
   directory with one MPI group and writes `DENSITY.dat`.
4. Record its reference with a build you trust:
   `--only <name> --record new.json`, then copy the entries into `reference.json`.
