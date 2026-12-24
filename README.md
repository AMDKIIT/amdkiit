<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="doc/manual/amdkiit_logo_dark.svg">
    <img src="doc/manual/amdkiit_logo.svg" alt="AMDKIIT" width="260">
  </picture>
</p>

<p align="center">
  <a href="https://github.com/AMDKIIT/amdkiit/releases/latest"><img alt="Release" src="https://img.shields.io/github/v/release/AMDKIIT/amdkiit"></a>
  <a href="https://github.com/AMDKIIT/amdkiit/actions/workflows/build.yml"><img alt="Build" src="https://github.com/AMDKIIT/amdkiit/actions/workflows/build.yml/badge.svg"></a>
  <a href="LICENSE"><img alt="License: MIT" src="https://img.shields.io/badge/license-MIT-blue.svg"></a>
</p>

**AMDKIIT** is a plane-wave, pseudopotential density functional theory code for
*ab initio* molecular dynamics at the higher rungs of density functionals, in
particular hybrid functionals, where exact exchange dominates the cost.
It is developed at the Indian Institute of Technology Kanpur with funding from
the National Supercomputing Mission (NSM) and C-DAC, Pune.

## Features

- Wavefunction optimization, geometry optimization (L-BFGS) and Born–Oppenheimer MD
- Closed-shell and open-shell (spin-polarized) calculations
- LDA, GGA and hybrid GGA functionals (e.g. PBE0) through LibXC
- Exact exchange with the adaptively compressed exchange (ACE) operator
- Timing report at the end of each run: wall-clock seconds and call counts of the main operations (`TIMING` block)
- Multiple time step (MTS) MD: hybrid on the outer step, GGA on the inner step
- Γ-point and *k*-point sampling (Monkhorst–Pack mesh or explicit list,
  time reversal, separate *q* mesh for exact exchange)
- Two electronic solvers: preconditioned conjugate-gradient minimization and
  self-consistent Davidson diagonalization with density mixing
- Band structures along a *k* path at fixed density (LDA and GGA)
- Density of states, total and projected on atomic orbitals (LDA and GGA)
- Norm-conserving pseudopotentials in CPMD (`.psp`) and UPF formats, with
  nonlinear core correction (NLCC) for UPF
- SINR thermostat, Kolafa wavefunction extrapolation, restart files
- MPI parallelization over plane waves plus MPI groups (exact-exchange task
  groups and *k*-point pools)

See the [user manual](https://github.com/AMDKIIT/amdkiit/releases/latest) for
which features can be combined.

## Quick start

Requirements: CMake ≥ 3.22, Fortran/C/C++ compilers (GNU, Intel oneAPI or NVHPC),
MPI, BLAS/LAPACK (OpenBLAS or oneMKL), FFTW3, LibXC (with Fortran bindings), yaml-cpp.

```bash
git clone https://github.com/AMDKIIT/amdkiit.git
cd amdkiit
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_PREFIX_PATH="<install roots of MPI, FFTW, LibXC, yaml-cpp, BLAS>"
cmake --build build -j
```

The executable is `build/src/amdkiit2.x`. Missing dependencies can be downloaded
and built automatically with `-DAMDKIIT_FETCH_DEPS=ON`. Recipes for macOS
(Homebrew), HPC clusters and Intel oneAPI/MKL are in [INSTALL.md](INSTALL.md).

Run a calculation with the YAML input file as the only argument:

```bash
mpirun -np 8 /path/to/amdkiit2.x input.yaml > amdkiit.out
```

Example inputs are in [`regtest/cases/`](regtest/cases), and fully explained
examples are in the user manual.

## Documentation

- **User manual (PDF):** attached to every
  [release](https://github.com/AMDKIIT/amdkiit/releases); LaTeX source in
  [`doc/manual/`](doc/manual)
- **Installation:** [INSTALL.md](INSTALL.md)
- **Quick regression suite:** [regtest/README.md](regtest/README.md)
- **Changes:** [CHANGELOG.md](CHANGELOG.md)

## Getting help and reporting problems

- **Bugs:** open an [issue](https://github.com/AMDKIIT/amdkiit/issues/new/choose)
  with your input, output and build details.
- **Questions about usage:** use
  [Discussions](https://github.com/AMDKIIT/amdkiit/discussions).
- **Contributing:** see [CONTRIBUTING.md](CONTRIBUTING.md).

## Citing AMDKIIT

If you use AMDKIIT in published work, please cite it as described in
[CITATION.cff](CITATION.cff) (GitHub's “Cite this repository” button).

## Contributors

- Prof. Nisanth N. Nair, IIT Kanpur
- Dr. Paramita Ghosh, CDAC, Pune
- Ms. Nisha Agrawal, CDAC, Pune
- Dr. Ritama Kar, IIT Kanpur
- Dr. Sudhir K. Sahoo, IIT Dharwad

Contact: amdkiit@gmail.com

## License

AMDKIIT is open source under the [MIT License](LICENSE).
Version 1.0 remains available under the
[`v1.0.0` release](https://github.com/AMDKIIT/amdkiit/releases/tag/v1.0.0).
