# Changelog

All notable changes to AMDKIIT are listed here. Versions follow
[Semantic Versioning](https://semver.org/).

## [Unreleased]

### Added

- Cell optimization, `TASK: CELL_OPTIMIZATION`. The atoms and the lattice are
  relaxed together from the analytic stress. The plane-wave basis is rebuilt
  when a fixed basis has converged, and a run can be restarted from
  `RESTART_CELL.<slot>`.
- `OUTPUT: STRESS: true` prints the stress and the pressure at the end of a
  run.
- With `USE_ACE`, a cell optimization or `OUTPUT: STRESS` sets `ACE_REFRESH` to
  5 if it is 0. The stress and the forces are wrong with a projector that is
  never refreshed.

## [2.0.5] - 2026-12-26

### Fixed

- Meta-GGA functionals (`MGGA_*`, `HYB_MGGA_*`) and hybrid LDA functionals
  (`HYB_LDA_*`) are not available, but the program accepted their names. The run
  then finished without this part of the exchange-correlation energy and
  potential and printed no message. Such a run now stops when the input is read.
  This includes `LOW_FUNC` of an MTS run. The versions 2.0.0 to 2.0.4 are affected.
  **Check old runs:** the energies, forces and orbitals of a run with one of these
  functionals are wrong. Repeat it with an LDA, GGA or hybrid GGA functional. All
  other runs were not affected.

### Changed

- New regression cases `xc_stop_*`. The test driver accepts inputs that must stop.

## [2.0.4] - 2026-12-25

### Fixed

- Geometry optimization and MD at the Gamma point with the conjugate-gradient
  minimizer (the default): if the SCF reached `MAX_STEPS` far from convergence,
  the forces were not calculated. Geometry optimization then used zero forces
  and could stop at once with "INITIAL GEOMETRY ALREADY CONVERGED". In MD the
  atoms moved without the correct forces and no message was printed. All earlier
  versions are affected. **Check old runs:** if the last SCF gradient of a
  geometry or MD step is above 3 times `GRAD_CUTOFF`, repeat the run with a
  larger `MAX_STEPS`. Runs with converged SCF cycles, *k*-point runs and
  Davidson runs were not affected.
- Open-shell runs with `SCALE_EXCHANGE`, `SCALE_CORRELATION` or `SCALE_XC`
  below 1: the scale factor was missing in the exchange-correlation potential.
  The SCF then converged to wrong orbitals, energies and forces. **Repeat such
  runs.** Closed-shell runs and runs without these keywords were not affected.
- Orthorhombic cells: the vector between two atoms was wrapped with a wrong
  cell length. The energy and forces were wrong when two atoms were several cell
  lengths apart (four or more in our test), which can happen in long MD runs.
  Other lattice types were not affected.

### Changed

- A run prints "WARNING: SCF NOT CONVERGED" when an SCF ends at `MAX_STEPS` (or
  `SCF_MAX`). A geometry is no longer reported as converged on the forces of an
  unconverged SCF.
- The regression references of ten geometry and MD runs with two SCF steps are
  new. The old geometry references contained zero forces.
- New regression cases `h2_scale_open` and `h2_ortho_wrap`. The reference of
  `h_exact_x`, an open-shell run with `SCALE_XC: 0`, is new.

## [2.0.3] - 2026-12-24

### Added

- Timing report at the end of every run: wall-clock time in seconds and the
  number of calls of the main phases and operations, averaged over the MPI
  ranks, with the load imbalance across ranks. It lists the ten most expensive
  sections and the call tree, with each section below its caller. The
  optional `TIMING` block sets the detail (`LEVEL`: 0 off, 1 default, 2
  kernels and communication, 3 per-iteration trace) and an optional CSV file
  (`FILE`). Results are unchanged.
- `RESTART: MAXRUNTIME` works for every `TASK`. Before, only the
  conjugate-gradient wavefunction optimization used it. Geometry optimization
  writes the coordinates and orbitals, MD finishes its step and writes the
  orbitals, and `BANDS` writes the eigenvalues of the finished *k* points.
- `tools/maxruntime_test.py` tests this for every task.

### Changed

- `Elapsed Time` and the times printed by the Davidson solver are wall-clock
  times. They were CPU times.

### Fixed

- `RESTART: MAXRUNTIME` used CPU time instead of wall time, so a run that waits
  for MPI or the disk stopped too late, and a run with threaded libraries too
  early. The run now also prints a message when it stops for this reason.
- With `MPI_GROUPS` > 1 the groups could decide differently at `MAXRUNTIME`
  and hang. All ranks now stop at the same iteration.
- With *k* points the restart at `MAXRUNTIME` was written only after the band
  energies, which can take longer than the minimization. It is now written at
  once and the band energies are skipped.
- With `RESTART: WRITE`, MD and the Davidson wavefunction optimization wrote no
  restart file. They now write it at the end of the run.
- A Davidson run with *k* points and `RESTART: READ` started from the density of
  the atoms. It now continues from the density of the orbitals that were read.

## [2.0.2] - 2026-12-21

Three errors in multi-species runs are fixed. They are in all earlier versions,
1.0.0 included. **Check your earlier calculations against this list and repeat
the affected ones.**

### Fixed

- Closed-shell runs in which some species has an odd total number of valence
  electrons (atoms of the species times valence electrons per atom), for example
  NH₃, HF, GaAs or glycine: the number of orbitals was rounded species by
  species, so one or more occupied orbitals were missing and all results were
  wrong. To check an old run: twice the "Total Number of Valence Orbital" in the
  output must equal the "Total Number of Valence Electrons". Open-shell and
  charged runs were not affected.
- CPMD-format (`.psp`) pseudopotentials with two or more species: the *s*
  projector of every species after the first was built on the radial grid of the
  first species. Energies and forces were wrong, or the run crashed, when a
  species listed second or later has a nonlocal *s* channel (`LMAX` of P or
  higher) and its file has another radial grid than the first one. The result
  depended on the order of the species. The size of the error varies: 0.003 Ha
  for CO and 0.018 Ha for SiO. Runs with one species, and runs where only
  species with `LMAX: S` follow the first (for example H₂O with O listed
  first), were not affected.
- UPF pseudopotentials with three or more species gave meaningless energies: a
  table for two species overwrote the projector data.
- More than 4 species overran the pseudopotential tables without a message. The
  limit is now 10, as documented, and more species stop the run.

- A neutral closed-shell run with an odd number of electrons now stops instead of
  adding an electron.

### Added

- `BANDS: DOS` and `BANDS: PDOS`: total density of states, and its projection on
  atomic orbitals (Löwdin), by species and shell and for every orbital, with the
  Löwdin populations. New input: `DOS`, `PDOS`, `DOS_SIGMA`. Output: `DOS.dat`,
  `PDOS.dat`, `PDOS_atoms.dat`.
- Commented plotting scripts in `tools/`: `plot_bands` and `plot_dos`, each for
  Python (`.py`) and gnuplot (`.gp`).

## [2.0.1] - 2026-12-21

### Added

- `TASK: BANDS`: band energies at fixed density along a *k* path, a list or a
  mesh, for closed- and open-shell systems with LDA and GGA functionals. New
  input: the `BANDS` block, `KPOINTS: PATH` and `LABELS`. Output: `bands.dat`,
  `EIGENVALUES.dat`, the band edges and gaps.
- `OUTPUT: WRITE_DENSITY` writes the density of a single-point run to
  `DENSITY.dat`, the input of `TASK: BANDS`.

### Fixed

- Γ-point Davidson SCF with an odd number of occupied bands: the density of the
  highest occupied band was left out when the next band was empty, which gave
  wrong energies (for example H₂). Even numbers of occupied bands, *k* points
  and the direct minimizer were not affected.
- UPF pseudopotentials: the nonlocal projectors had one factor of *r* too many
  (`PP_BETA` holds *r*β, not β). Energies, forces and orbital energies of every
  2.0.0 calculation with UPF files are wrong and must be repeated. CPMD-format
  (`.psp`) calculations were not affected.

## [2.0.0] - 2026-12-13

First release of the rewritten code. The executable is now `amdkiit2.x`.

### Added

- *k*-point sampling: Monkhorst–Pack meshes and explicit lists, time-reversal
  symmetry, *k*-point pools, and a separate *q* mesh for exact exchange.
- Hybrid functionals with *k* points, including the ACE operator.
- Self-consistent Davidson diagonalization with Pulay/linear density mixing,
  as an alternative to direct minimization (`ELECTRONIC_SOLVER: davidson`).
- Open-shell (spin-polarized) hybrid calculations with ACE.
- Multiple time step (MTS) molecular dynamics.
- Nonlinear core correction (NLCC) for UPF pseudopotentials.
- MPI groups: task groups for exact exchange and *k*-point pools.
- Kolafa wavefunction extrapolation in Born–Oppenheimer MD.
- Quick regression suite (`regtest/`): most features, a few steps each.

### Changed

- New CMake build (CMake ≥ 3.22) with presets, out-of-source builds, support for
  GNU, Intel oneAPI/MKL and NVHPC, and optional automatic download of dependencies
  (`AMDKIIT_FETCH_DEPS`). yaml-cpp no longer has to be copied into the source tree.
- Source reorganized into `src/<component>/`.
- New user manual (LaTeX source in `doc/manual/`).

## [1.0.0] - 2024-04-24

First public version. See the
[v1.0.0 release](https://github.com/AMDKIIT/amdkiit/releases/tag/v1.0.0).

[2.0.5]: https://github.com/AMDKIIT/amdkiit/releases/tag/v2.0.5
[2.0.4]: https://github.com/AMDKIIT/amdkiit/releases/tag/v2.0.4
[2.0.3]: https://github.com/AMDKIIT/amdkiit/releases/tag/v2.0.3
[2.0.2]: https://github.com/AMDKIIT/amdkiit/releases/tag/v2.0.2
[2.0.1]: https://github.com/AMDKIIT/amdkiit/releases/tag/v2.0.1
[2.0.0]: https://github.com/AMDKIIT/amdkiit/releases/tag/v2.0.0
[1.0.0]: https://github.com/AMDKIIT/amdkiit/releases/tag/v1.0.0
