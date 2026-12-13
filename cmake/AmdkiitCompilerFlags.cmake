# Compiler flag presets keyed by CMAKE_*_COMPILER_ID.
# Included after project() so compiler IDs are known.

# Default build type: Release (never force Debug).
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS
    Debug Release RelWithDebInfo MinSizeRel)
endif()

message(STATUS "Build type: ${CMAKE_BUILD_TYPE}")
message(STATUS "Fortran compiler: ${CMAKE_Fortran_COMPILER_ID} (${CMAKE_Fortran_COMPILER})")
message(STATUS "C compiler: ${CMAKE_C_COMPILER_ID} (${CMAKE_C_COMPILER})")
message(STATUS "CXX compiler: ${CMAKE_CXX_COMPILER_ID} (${CMAKE_CXX_COMPILER})")

# ---------------------------------------------------------------------------
# IntelLLVM / classic Intel
# ---------------------------------------------------------------------------
if(CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
  set(CMAKE_Fortran_FLAGS_DEBUG
    "-g -O0 -fp-model=strict -pc64 -funroll-loops -heap-arrays 64 -align array64byte -finline-functions -fpe0 -check all"
    CACHE STRING "Fortran Debug flags (Intel)" FORCE)
  set(CMAKE_Fortran_FLAGS_RELEASE
    "-O2 -fp-model=precise -align array64byte -heap-arrays 64"
    CACHE STRING "Fortran Release flags (Intel)" FORCE)
  set(CMAKE_Fortran_FLAGS_RELWITHDEBINFO
    "-O2 -g -fp-model=precise -align array64byte -heap-arrays 64"
    CACHE STRING "Fortran RelWithDebInfo flags (Intel)" FORCE)

# ---------------------------------------------------------------------------
# GNU
# ---------------------------------------------------------------------------
elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  # -fallow-argument-mismatch: the MPI wrappers no longer need it (USE mpi), but
  # BLAS calls that pass COMPLEX(8) arrays as REAL(8) (DGEMM/DDOT/DSCAL in
  # wfn_initialize.f90, and possibly others) still do.
  set(CMAKE_Fortran_FLAGS_DEBUG
    "-g -O0 -fbacktrace -ffpe-trap=zero -fcheck=all -fallow-argument-mismatch"
    CACHE STRING "Fortran Debug flags (GNU)" FORCE)
  set(CMAKE_Fortran_FLAGS_RELEASE
    "-O2 -funroll-loops -fallow-argument-mismatch"
    CACHE STRING "Fortran Release flags (GNU)" FORCE)
  set(CMAKE_Fortran_FLAGS_RELWITHDEBINFO
    "-O2 -g -fbacktrace -fallow-argument-mismatch"
    CACHE STRING "Fortran RelWithDebInfo flags (GNU)" FORCE)

# ---------------------------------------------------------------------------
# NVHPC
# ---------------------------------------------------------------------------
elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC")
  set(CMAKE_Fortran_FLAGS_DEBUG
    "-g -O0 -Mrecursive -Minfo=accel"
    CACHE STRING "Fortran Debug flags (NVHPC)" FORCE)
  set(CMAKE_Fortran_FLAGS_RELEASE
    "-O2 -Mrecursive"
    CACHE STRING "Fortran Release flags (NVHPC)" FORCE)
  set(CMAKE_Fortran_FLAGS_RELWITHDEBINFO
    "-O2 -g -Mrecursive"
    CACHE STRING "Fortran RelWithDebInfo flags (NVHPC)" FORCE)
  if(USE_OPENACC)
    string(APPEND CMAKE_Fortran_FLAGS_DEBUG " -acc -fast")
    string(APPEND CMAKE_Fortran_FLAGS_RELEASE " -acc -fast")
    string(APPEND CMAKE_Fortran_FLAGS_RELWITHDEBINFO " -acc -fast")
  endif()

else()
  message(WARNING
    "Unrecognized Fortran compiler ID '${CMAKE_Fortran_COMPILER_ID}'. "
    "Using CMake default flags; set CMAKE_Fortran_FLAGS_* as needed.")
endif()
