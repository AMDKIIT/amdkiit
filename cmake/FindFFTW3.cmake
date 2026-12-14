# FindFFTW3.cmake — locate double-precision FFTW3 and expose FFTW3::fftw3.
#
# Prefer a CONFIG package's variables when present; otherwise pkg-config /
# find_library. Always synthesize FFTW3::fftw3 when headers + library exist
# (Homebrew's FFTW3Config.cmake does not export an imported target).

if(TARGET FFTW3::fftw3)
  set(FFTW3_FOUND TRUE)
  return()
endif()

# Config mode (does not re-enter this Find module). FFTW 3.3.10 packages
# (e.g. Ubuntu 24.04) ship an FFTW3Config.cmake that includes a missing
# FFTW3LibraryDepends.cmake without OPTIONAL, which is a hard CMake error.
# Use the config package only when that file is present; otherwise fall
# through to pkg-config / find_library below.
find_path(_fftw3_cfg_dir NAMES FFTW3Config.cmake
  PATH_SUFFIXES lib/cmake/fftw3 lib64/cmake/fftw3
                lib/${CMAKE_LIBRARY_ARCHITECTURE}/cmake/fftw3)
set(_fftw3_cfg_ok TRUE)
if(_fftw3_cfg_dir)
  file(READ "${_fftw3_cfg_dir}/FFTW3Config.cmake" _fftw3_cfg_text)
  if(_fftw3_cfg_text MATCHES "FFTW3LibraryDepends\\.cmake\"?[ \t]*\\)"
     AND NOT EXISTS "${_fftw3_cfg_dir}/FFTW3LibraryDepends.cmake")
    set(_fftw3_cfg_ok FALSE)
    message(STATUS "FFTW3: ignoring broken ${_fftw3_cfg_dir}/FFTW3Config.cmake")
  endif()
  unset(_fftw3_cfg_text)
endif()
if(_fftw3_cfg_ok)
  find_package(FFTW3 ${FFTW3_FIND_VERSION} CONFIG QUIET)
endif()
unset(_fftw3_cfg_dir CACHE)
unset(_fftw3_cfg_ok)

# Homebrew / some distros: Config sets FFTW3_LIBRARIES + INCLUDE_DIRS only.
if(NOT TARGET FFTW3::fftw3 AND DEFINED FFTW3_LIBRARIES AND DEFINED FFTW3_INCLUDE_DIRS)
  find_library(_fftw3_loc NAMES ${FFTW3_LIBRARIES} fftw3 HINTS ${FFTW3_LIBRARY_DIRS})
  if(_fftw3_loc)
    add_library(FFTW3::fftw3 UNKNOWN IMPORTED)
    set_target_properties(FFTW3::fftw3 PROPERTIES
      IMPORTED_LOCATION "${_fftw3_loc}"
      INTERFACE_INCLUDE_DIRECTORIES "${FFTW3_INCLUDE_DIRS}")
    set(FFTW3_LIBRARY "${_fftw3_loc}")
    set(FFTW3_INCLUDE_DIR "${FFTW3_INCLUDE_DIRS}")
  endif()
  unset(_fftw3_loc)
endif()

if(NOT TARGET FFTW3::fftw3)
  find_package(PkgConfig QUIET)
  if(PkgConfig_FOUND)
    pkg_check_modules(PC_FFTW3 QUIET fftw3)
  endif()

  find_path(FFTW3_INCLUDE_DIR
    NAMES fftw3.h
    HINTS ${PC_FFTW3_INCLUDE_DIRS} ${FFTW3_ROOT} ENV FFTW3_ROOT
    PATH_SUFFIXES include)

  find_library(FFTW3_LIBRARY
    NAMES fftw3
    HINTS ${PC_FFTW3_LIBRARY_DIRS} ${FFTW3_ROOT} ENV FFTW3_ROOT
    PATH_SUFFIXES lib lib64)
endif()

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(FFTW3
  REQUIRED_VARS FFTW3_LIBRARY FFTW3_INCLUDE_DIR)

if(FFTW3_FOUND AND NOT TARGET FFTW3::fftw3)
  add_library(FFTW3::fftw3 UNKNOWN IMPORTED)
  set_target_properties(FFTW3::fftw3 PROPERTIES
    IMPORTED_LOCATION "${FFTW3_LIBRARY}"
    INTERFACE_INCLUDE_DIRECTORIES "${FFTW3_INCLUDE_DIR}")
endif()

mark_as_advanced(FFTW3_INCLUDE_DIR FFTW3_LIBRARY)
