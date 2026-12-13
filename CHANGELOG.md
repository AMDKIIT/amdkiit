# Changelog

All notable changes to AMDKIIT are listed here. Versions follow
[Semantic Versioning](https://semver.org/).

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

[2.0.0]: https://github.com/AMDKIIT/amdkiit/releases/tag/v2.0.0
[1.0.0]: https://github.com/AMDKIIT/amdkiit/releases/tag/v1.0.0
