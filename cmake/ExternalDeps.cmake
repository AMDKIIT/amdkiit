# Optional fallback builds for third-party deps (opt-in via AMDKIIT_FETCH_DEPS).
# Single shared module for all compilers — no per-compiler copies, no
# configure-time deletion of dependency trees, no git clone into parent of build.

include(FetchContent)
include(ExternalProject)

set(AMDKIIT_DEPS_PREFIX "${CMAKE_BINARY_DIR}/_deps" CACHE PATH
  "Prefix for optionally fetched third-party dependencies")

# ---------------------------------------------------------------------------
# yaml-cpp — FetchContent with pinned tag under the binary dir
# ---------------------------------------------------------------------------
if(NOT TARGET yaml-cpp::yaml-cpp AND NOT TARGET yaml-cpp)
  message(STATUS "ExternalDeps: FetchContent yaml-cpp (tag ${AMDKIIT_YAML_CPP_TAG})")
  FetchContent_Declare(
    yaml-cpp
    GIT_REPOSITORY https://github.com/jbeder/yaml-cpp.git
    GIT_TAG        ${AMDKIIT_YAML_CPP_TAG}
    GIT_SHALLOW    TRUE
  )
  set(YAML_CPP_BUILD_TESTS OFF CACHE BOOL "" FORCE)
  set(YAML_CPP_BUILD_TOOLS OFF CACHE BOOL "" FORCE)
  set(YAML_CPP_BUILD_CONTRIB OFF CACHE BOOL "" FORCE)
  set(YAML_BUILD_SHARED_LIBS OFF CACHE BOOL "" FORCE)
  FetchContent_MakeAvailable(yaml-cpp)
  if(NOT TARGET yaml-cpp::yaml-cpp AND TARGET yaml-cpp)
    add_library(yaml-cpp::yaml-cpp ALIAS yaml-cpp)
  endif()
endif()

# ---------------------------------------------------------------------------
# FFTW3 — ExternalProject (reference build; install under binary dir)
# ---------------------------------------------------------------------------
if(NOT TARGET FFTW3::fftw3)
  message(STATUS "ExternalDeps: ExternalProject FFTW ${AMDKIIT_FFTW_VERSION}")
  ExternalProject_Add(fftw3_ext
    URL https://www.fftw.org/fftw-${AMDKIIT_FFTW_VERSION}.tar.gz
    PREFIX ${AMDKIIT_DEPS_PREFIX}/fftw3-ext
    INSTALL_DIR ${AMDKIIT_DEPS_PREFIX}/fftw3
    CONFIGURE_COMMAND <SOURCE_DIR>/configure
      --prefix=<INSTALL_DIR>
      --enable-shared
      --disable-dependency-tracking
    BUILD_COMMAND $(MAKE)
    INSTALL_COMMAND $(MAKE) install
    UPDATE_COMMAND ""
    BUILD_BYPRODUCTS
      <INSTALL_DIR>/lib/libfftw3${CMAKE_SHARED_LIBRARY_SUFFIX}
      <INSTALL_DIR>/lib/libfftw3.a
  )
  set(_fftw_inc "${AMDKIIT_DEPS_PREFIX}/fftw3/include")
  set(_fftw_lib "${AMDKIIT_DEPS_PREFIX}/fftw3/lib/libfftw3${CMAKE_SHARED_LIBRARY_SUFFIX}")
  file(MAKE_DIRECTORY "${_fftw_inc}")
  add_library(FFTW3::fftw3 SHARED IMPORTED GLOBAL)
  set_target_properties(FFTW3::fftw3 PROPERTIES
    IMPORTED_LOCATION "${_fftw_lib}"
    INTERFACE_INCLUDE_DIRECTORIES "${_fftw_inc}")
  add_dependencies(FFTW3::fftw3 fftw3_ext)
endif()

# ---------------------------------------------------------------------------
# Reference LAPACK / BLAS
# ---------------------------------------------------------------------------
if(NOT TARGET BLAS::BLAS OR NOT TARGET LAPACK::LAPACK)
  if(NOT TARGET LAPACK::LAPACK)
    message(STATUS "ExternalDeps: ExternalProject LAPACK ${AMDKIIT_LAPACK_VERSION}")
    ExternalProject_Add(lapack_ext
      URL https://github.com/Reference-LAPACK/lapack/archive/v${AMDKIIT_LAPACK_VERSION}.tar.gz
      PREFIX ${AMDKIIT_DEPS_PREFIX}/lapack-ext
      INSTALL_DIR ${AMDKIIT_DEPS_PREFIX}/lapack
      CMAKE_ARGS
        -DCMAKE_INSTALL_PREFIX=<INSTALL_DIR>
        -DCMAKE_BUILD_TYPE=Release
        -DBUILD_SHARED_LIBS=ON
        -DCBLAS=OFF
        -DLAPACKE=OFF
      UPDATE_COMMAND ""
      BUILD_BYPRODUCTS
        <INSTALL_DIR>/lib/liblapack${CMAKE_SHARED_LIBRARY_SUFFIX}
        <INSTALL_DIR>/lib/libblas${CMAKE_SHARED_LIBRARY_SUFFIX}
    )
    set(_lapack_lib "${AMDKIIT_DEPS_PREFIX}/lapack/lib/liblapack${CMAKE_SHARED_LIBRARY_SUFFIX}")
    set(_blas_lib "${AMDKIIT_DEPS_PREFIX}/lapack/lib/libblas${CMAKE_SHARED_LIBRARY_SUFFIX}")
    add_library(LAPACK::LAPACK SHARED IMPORTED GLOBAL)
    set_target_properties(LAPACK::LAPACK PROPERTIES IMPORTED_LOCATION "${_lapack_lib}")
    add_dependencies(LAPACK::LAPACK lapack_ext)
    if(NOT TARGET BLAS::BLAS)
      add_library(BLAS::BLAS SHARED IMPORTED GLOBAL)
      set_target_properties(BLAS::BLAS PROPERTIES IMPORTED_LOCATION "${_blas_lib}")
      add_dependencies(BLAS::BLAS lapack_ext)
    endif()
  endif()
endif()

# ---------------------------------------------------------------------------
# LibXC (C + Fortran 2003 bindings)
# ---------------------------------------------------------------------------
if(NOT TARGET Libxc::xcf03)
  message(STATUS "ExternalDeps: ExternalProject LibXC ${AMDKIIT_LIBXC_VERSION}")
  ExternalProject_Add(libxc_ext
    URL https://gitlab.com/libxc/libxc/-/archive/${AMDKIIT_LIBXC_VERSION}/libxc-${AMDKIIT_LIBXC_VERSION}.tar.bz2
    PREFIX ${AMDKIIT_DEPS_PREFIX}/libxc-ext
    INSTALL_DIR ${AMDKIIT_DEPS_PREFIX}/libxc
    CMAKE_ARGS
      -DCMAKE_INSTALL_PREFIX=<INSTALL_DIR>
      -DCMAKE_BUILD_TYPE=Release
      -DBUILD_SHARED_LIBS=ON
      -DENABLE_FORTRAN=ON
      -DBUILD_TESTING=OFF
    UPDATE_COMMAND ""
    BUILD_BYPRODUCTS
      <INSTALL_DIR>/lib/libxc${CMAKE_SHARED_LIBRARY_SUFFIX}
      <INSTALL_DIR>/lib/libxcf03${CMAKE_SHARED_LIBRARY_SUFFIX}
  )
  set(_libxc_inc "${AMDKIIT_DEPS_PREFIX}/libxc/include")
  file(MAKE_DIRECTORY "${_libxc_inc}")
  add_library(Libxc::xc SHARED IMPORTED GLOBAL)
  set_target_properties(Libxc::xc PROPERTIES
    IMPORTED_LOCATION "${AMDKIIT_DEPS_PREFIX}/libxc/lib/libxc${CMAKE_SHARED_LIBRARY_SUFFIX}"
    INTERFACE_INCLUDE_DIRECTORIES "${_libxc_inc}")
  add_dependencies(Libxc::xc libxc_ext)
  add_library(Libxc::xcf03 SHARED IMPORTED GLOBAL)
  set_target_properties(Libxc::xcf03 PROPERTIES
    IMPORTED_LOCATION "${AMDKIIT_DEPS_PREFIX}/libxc/lib/libxcf03${CMAKE_SHARED_LIBRARY_SUFFIX}"
    INTERFACE_INCLUDE_DIRECTORIES "${_libxc_inc}"
    INTERFACE_LINK_LIBRARIES Libxc::xc)
  add_dependencies(Libxc::xcf03 libxc_ext)
endif()
