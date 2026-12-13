# Building AMDKIIT

Out-of-source builds only. Configure from the top-level directory of the repository.

## Requirements

| Dependency | Notes |
| --- | --- |
| CMake ≥ 3.22 | |
| Fortran, C, C++ compilers | GNU, Intel oneAPI, or NVHPC |
| MPI | Fortran + C + CXX (`find_package(MPI REQUIRED)`) |
| BLAS / LAPACK | OpenBLAS, netlib, or Intel oneMKL (`-DUSE_MKL=ON`) |
| FFTW3 | double-precision (`libfftw3`); MKL DFTI is **not** used yet |
| LibXC | Fortran 2003 bindings (`libxcf03` / `Libxc::xcf03`) |
| yaml-cpp | |

Set `FC` / `CC` / `CXX` (or `-DCMAKE_*_COMPILER=...`) yourself.
`-DUSE_GNU=ON` / `-DUSE_INTEL=ON` are optional compiler *hints* only.

## Configure and build

`build` is just a directory name: CMake writes object files, modules, and
`amdkiit2.x` there so the source tree stays clean. **Release** is the
optimized build type (default if `CMAKE_BUILD_TYPE` is unset). Use **Debug**
for extra checks.

```bash
cmake -S . -B build \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="<MPI;FFTW;LibXC;yaml-cpp;BLAS roots>"

cmake --build build -j
```

The binary is `build/src/amdkiit2.x`.

If packages are missing, install them, pass `CMAKE_PREFIX_PATH`, or:

```bash
cmake -S . -B build -DAMDKIIT_FETCH_DEPS=ON
```

### macOS (Homebrew)

OpenBLAS is keg-only, so include its prefix:

```bash
cmake -S . -B build \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="/opt/homebrew;/opt/homebrew/opt/openblas" \
  -DUSE_MKL=OFF
cmake --build build -j
```

Packages used on one verified Mac: `open-mpi`, `fftw`, `libxc`, `yaml-cpp`,
`openblas`.

### HPC (modules)

```bash
module load cmake gcc openmpi fftw libxc yaml-cpp openblas   # names vary
export FC=mpif90 CC=mpicc CXX=mpicxx
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

Intel + MKL:

```bash
source /opt/intel/oneapi/setvars.sh   # or site equivalent
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DUSE_INTEL=ON -DUSE_MKL=ON
```

## Presets

From this directory:

```bash
cmake --preset gnu-release
cmake --build --preset gnu-release
```

| Preset | Meaning |
| --- | --- |
| `gnu-release` | GNU, Release, system packages |
| `gnu-release-homebrew` | same + Homebrew `CMAKE_PREFIX_PATH` (macOS) |
| `intel-mkl-release` | Intel MPI compilers + oneMKL |
| `debug-checks` | GNU Debug (bounds / FP traps) |

## Source layout

Live sources are under `src/` (`core`, `mpi`, `io`, `cell`, `fft`,
`electronic`, `ions`, `opt`, `md`, `external`). Generated `version.f90` is
written to `<build>/generated/`, not the source tree.
