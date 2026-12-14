#******************************************************************************
# AMDKIIT — top-level CMake (Phase 1a–1d)
#******************************************************************************
# Prefer user-set FC/CC/CXX or -DCMAKE_*_COMPILER=...
# Optional hints: -DUSE_GNU=ON or -DUSE_INTEL=ON (never required).
# Out-of-source builds only. Default build type: Release.
#******************************************************************************
cmake_minimum_required(VERSION 3.22)

# ---------------------------------------------------------------------------
# Optional compiler hints (before project(); no FATAL_ERROR if unset)
# ---------------------------------------------------------------------------
option(USE_INTEL "Hint: prefer Intel oneAPI MPI compilers if unset" OFF)
option(USE_GNU "Hint: prefer GNU MPI wrappers if unset" OFF)
option(USE_OPENACC "Enable OpenACC flags for NVHPC" OFF)
option(USE_MKL "Prefer Intel oneMKL for BLAS/LAPACK(/FFT)" OFF)
option(AMDKIIT_FETCH_DEPS
  "If system packages are missing, fetch/build deps under the binary dir" OFF)

if(USE_INTEL AND USE_GNU)
  message(WARNING
    "Both USE_INTEL and USE_GNU are ON; ignoring both hints. "
    "Set FC/CC/CXX (or CMAKE_*_COMPILER) explicitly, or enable only one hint.")
  set(USE_INTEL OFF)
  set(USE_GNU OFF)
endif()

# Only apply hints when the user has not already chosen compilers.
if(USE_INTEL)
  if(NOT DEFINED CMAKE_C_COMPILER AND NOT DEFINED ENV{CC})
    set(CMAKE_C_COMPILER "mpiicx")
  endif()
  if(NOT DEFINED CMAKE_CXX_COMPILER AND NOT DEFINED ENV{CXX})
    set(CMAKE_CXX_COMPILER "mpiicpx")
  endif()
  if(NOT DEFINED CMAKE_Fortran_COMPILER AND NOT DEFINED ENV{FC})
    set(CMAKE_Fortran_COMPILER "mpiifx")
  endif()
elseif(USE_GNU)
  if(NOT DEFINED CMAKE_C_COMPILER AND NOT DEFINED ENV{CC})
    set(CMAKE_C_COMPILER "mpicc")
  endif()
  if(NOT DEFINED CMAKE_CXX_COMPILER AND NOT DEFINED ENV{CXX})
    set(CMAKE_CXX_COMPILER "mpicxx")
  endif()
  if(NOT DEFINED CMAKE_Fortran_COMPILER AND NOT DEFINED ENV{FC})
    set(CMAKE_Fortran_COMPILER "mpif90")
  endif()
elseif(USE_OPENACC)
  if(NOT DEFINED CMAKE_C_COMPILER AND NOT DEFINED ENV{CC})
    set(CMAKE_C_COMPILER "nvc")
  endif()
  if(NOT DEFINED CMAKE_CXX_COMPILER AND NOT DEFINED ENV{CXX})
    set(CMAKE_CXX_COMPILER "nvc++")
  endif()
  if(NOT DEFINED CMAKE_Fortran_COMPILER AND NOT DEFINED ENV{FC})
    set(CMAKE_Fortran_COMPILER "nvfortran")
  endif()
endif()

project(amdkiit2 VERSION 2.0.0 LANGUAGES C CXX Fortran)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

include(AmdkiitCompilerFlags)

# Pinned versions used only by the optional ExternalDeps fallback
set(AMDKIIT_FFTW_VERSION "3.3.10" CACHE STRING "FFTW version for AMDKIIT_FETCH_DEPS")
set(AMDKIIT_LAPACK_VERSION "3.12.0" CACHE STRING "LAPACK version for AMDKIIT_FETCH_DEPS")
set(AMDKIIT_LIBXC_VERSION "7.0.0" CACHE STRING "LibXC version for AMDKIIT_FETCH_DEPS")
set(AMDKIIT_YAML_CPP_TAG "0.8.0" CACHE STRING "yaml-cpp git tag for AMDKIIT_FETCH_DEPS")

message(STATUS "PROJECT VERSION: ${PROJECT_VERSION}")
string(TIMESTAMP CURRENT_DATE "%d-%m-%Y")
string(TIMESTAMP CURRENT_TIME "%H:%M:%S")
message(STATUS "DATE: ${CURRENT_DATE}  TIME: ${CURRENT_TIME}")

# Generated sources go under the binary dir — never write into the source tree.
set(AMDKIIT_GENERATED_DIR "${CMAKE_BINARY_DIR}/generated")
file(MAKE_DIRECTORY "${AMDKIIT_GENERATED_DIR}")
configure_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/version.h.in"
  "${AMDKIIT_GENERATED_DIR}/version.f90"
  @ONLY)

# ---------------------------------------------------------------------------
# Dependencies — find_package first; optional fetch fallback
# ---------------------------------------------------------------------------
find_package(MPI REQUIRED COMPONENTS Fortran C CXX)

# BLAS / LAPACK (or MKL)
set(_amdkiit_need_fetch FALSE)
if(USE_MKL)
  # Prefer official oneMKL config when MKLROOT / MKLCONFIG is available.
  if(DEFINED ENV{MKLROOT} AND EXISTS "$ENV{MKLROOT}/lib/cmake/mkl/MKLConfig.cmake")
    set(MKL_DIR "$ENV{MKLROOT}/lib/cmake/mkl")
  endif()
  find_package(MKL CONFIG QUIET)
  if(MKL_FOUND OR TARGET MKL::MKL)
    set(AMDKIIT_MATH_TARGET MKL::MKL)
    message(STATUS "Using Intel oneMKL (MKL::MKL)")
  else()
    message(WARNING "USE_MKL=ON but MKLConfig not found; falling back to BLAS/LAPACK")
  endif()
endif()

if(NOT AMDKIIT_MATH_TARGET)
  find_package(BLAS)
  find_package(LAPACK)
  if(BLAS_FOUND AND LAPACK_FOUND)
    if(NOT TARGET BLAS::BLAS)
      add_library(BLAS::BLAS INTERFACE IMPORTED)
      set_target_properties(BLAS::BLAS PROPERTIES
        INTERFACE_LINK_LIBRARIES "${BLAS_LIBRARIES}")
    endif()
    if(NOT TARGET LAPACK::LAPACK)
      add_library(LAPACK::LAPACK INTERFACE IMPORTED)
      set_target_properties(LAPACK::LAPACK PROPERTIES
        INTERFACE_LINK_LIBRARIES "${LAPACK_LIBRARIES}")
    endif()
    set(AMDKIIT_MATH_TARGET LAPACK::LAPACK)
    message(STATUS "BLAS: ${BLAS_LIBRARIES}")
    message(STATUS "LAPACK: ${LAPACK_LIBRARIES}")
  else()
    set(_amdkiit_need_fetch TRUE)
  endif()
endif()

find_package(FFTW3 QUIET)
if(NOT FFTW3_FOUND OR NOT TARGET FFTW3::fftw3)
  set(_amdkiit_need_fetch TRUE)
  message(STATUS "FFTW3 not found via find_package")
else()
  message(STATUS "FFTW3: using FFTW3::fftw3")
endif()

# Some LibXC packages (e.g. Ubuntu 24.04) ship LibxcConfig.cmake without the
# Fortran targets file; asking that config for the Fortran component is a hard
# CMake error. Use the config package only when LibxcTargets-Fortran.cmake is
# present; otherwise fall through to pkg-config, then AMDKIIT_FETCH_DEPS.
find_path(_libxc_cfg_dir NAMES LibxcConfig.cmake
  PATH_SUFFIXES lib/cmake/Libxc lib64/cmake/Libxc share/cmake/Libxc
                lib/${CMAKE_LIBRARY_ARCHITECTURE}/cmake/Libxc)
if(NOT _libxc_cfg_dir OR EXISTS "${_libxc_cfg_dir}/LibxcTargets-Fortran.cmake")
  find_package(Libxc CONFIG QUIET COMPONENTS Fortran)
else()
  message(STATUS "LibXC: ${_libxc_cfg_dir} has no Fortran targets; skipping its CMake config")
endif()
unset(_libxc_cfg_dir CACHE)
if(NOT Libxc_FOUND OR NOT TARGET Libxc::xcf03)
  # pkg-config fallback for Fortran bindings
  find_package(PkgConfig QUIET)
  if(PkgConfig_FOUND)
    pkg_check_modules(PC_LIBXCF03 QUIET libxcf03)
  endif()
  if(PC_LIBXCF03_FOUND)
    add_library(Libxc::xc UNKNOWN IMPORTED)
    find_library(_libxc_c NAMES xc HINTS ${PC_LIBXCF03_LIBRARY_DIRS})
    find_library(_libxc_f NAMES xcf03 HINTS ${PC_LIBXCF03_LIBRARY_DIRS})
    find_path(_libxc_inc NAMES xc.h HINTS ${PC_LIBXCF03_INCLUDE_DIRS})
    set_target_properties(Libxc::xc PROPERTIES
      IMPORTED_LOCATION "${_libxc_c}"
      INTERFACE_INCLUDE_DIRECTORIES "${_libxc_inc}")
    add_library(Libxc::xcf03 UNKNOWN IMPORTED)
    set_target_properties(Libxc::xcf03 PROPERTIES
      IMPORTED_LOCATION "${_libxc_f}"
      INTERFACE_INCLUDE_DIRECTORIES "${_libxc_inc}"
      INTERFACE_LINK_LIBRARIES Libxc::xc)
    unset(_libxc_c)
    unset(_libxc_f)
    unset(_libxc_inc)
    message(STATUS "LibXC: using pkg-config libxcf03")
  else()
    set(_amdkiit_need_fetch TRUE)
    message(STATUS "LibXC (xcf03) not found via find_package/pkg-config")
  endif()
else()
  message(STATUS "LibXC: using Libxc::xcf03")
endif()

find_package(yaml-cpp CONFIG QUIET)
if(NOT TARGET yaml-cpp::yaml-cpp AND NOT TARGET yaml-cpp)
  set(_amdkiit_need_fetch TRUE)
  message(STATUS "yaml-cpp not found via find_package")
else()
  if(NOT TARGET yaml-cpp::yaml-cpp AND TARGET yaml-cpp)
    add_library(yaml-cpp::yaml-cpp ALIAS yaml-cpp)
  endif()
  message(STATUS "yaml-cpp: found")
endif()

if(_amdkiit_need_fetch)
  if(AMDKIIT_FETCH_DEPS)
    include(ExternalDeps)
  else()
    set(_missing "")
    if(NOT AMDKIIT_MATH_TARGET AND NOT TARGET LAPACK::LAPACK)
      list(APPEND _missing "BLAS/LAPACK (or -DUSE_MKL=ON)")
    endif()
    if(NOT TARGET FFTW3::fftw3)
      list(APPEND _missing "FFTW3")
    endif()
    if(NOT TARGET Libxc::xcf03)
      list(APPEND _missing "LibXC (Fortran/xcf03)")
    endif()
    if(NOT TARGET yaml-cpp::yaml-cpp)
      list(APPEND _missing "yaml-cpp")
    endif()
    if(_missing)
      list(JOIN _missing ", " _missing_str)
      message(FATAL_ERROR
        "Missing dependencies: ${_missing_str}\n"
        "Install them system-wide (e.g. Homebrew: fftw libxc yaml-cpp openblas),\n"
        "pass -DCMAKE_PREFIX_PATH=..., or reconfigure with -DAMDKIIT_FETCH_DEPS=ON.")
    endif()
  endif()
endif()

# ---------------------------------------------------------------------------
# Fortran/C++ interop check (yaml bridge)
# ---------------------------------------------------------------------------
include(FortranCInterface)
FortranCInterface_VERIFY(CXX)

set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Bundled imported deps — consumed by src/ via PUBLIC link, not global includes.
add_library(amdkiit_deps INTERFACE)
target_link_libraries(amdkiit_deps INTERFACE
  MPI::MPI_Fortran
  MPI::MPI_CXX
  FFTW3::fftw3
  Libxc::xcf03)
if(AMDKIIT_MATH_TARGET)
  target_link_libraries(amdkiit_deps INTERFACE ${AMDKIIT_MATH_TARGET})
else()
  target_link_libraries(amdkiit_deps INTERFACE LAPACK::LAPACK BLAS::BLAS)
endif()
# MKL DFTI is not a drop-in for the dfftw_* calls; FFTW3 stays required.

add_subdirectory(src)
