# Domain OBJECT libraries feed a single `amdkiit` object library so Fortran
# module dependencies are scanned together. The executable is only the drivers.
#
# Layout (Phase 1c):
#   core / mpi / io / cell / fft / electronic / ions / opt / md / external

set(CMAKE_Fortran_MODULE_DIRECTORY "${CMAKE_BINARY_DIR}/mod")
file(MAKE_DIRECTORY "${CMAKE_Fortran_MODULE_DIRECTORY}")

add_library(amdkiit OBJECT)
set_target_properties(amdkiit PROPERTIES
  Fortran_MODULE_DIRECTORY "${CMAKE_Fortran_MODULE_DIRECTORY}"
  POSITION_INDEPENDENT_CODE ON)
target_include_directories(amdkiit PUBLIC
  "${CMAKE_Fortran_MODULE_DIRECTORY}"
  "${AMDKIIT_GENERATED_DIR}")
target_link_libraries(amdkiit PUBLIC amdkiit_deps)
target_compile_definitions(amdkiit PRIVATE VERSION="${PROJECT_VERSION}")

# Generated version module (never written into the source tree).
target_sources(amdkiit PRIVATE "${AMDKIIT_GENERATED_DIR}/version.f90")

# yaml Fortran modules must exist before yamlread.f90 (in io/) compiles.
add_subdirectory(external)
add_subdirectory(core)
add_subdirectory(mpi)
add_subdirectory(io)
add_subdirectory(cell)
add_subdirectory(fft)
add_subdirectory(electronic)
add_subdirectory(ions)
add_subdirectory(stress)
add_subdirectory(opt)
add_subdirectory(md)

add_executable(${PROJECT_NAME}.x
  main.f90
  init_module.f90
  set_environment.f90)
set_target_properties(${PROJECT_NAME}.x PROPERTIES
  LINKER_LANGUAGE Fortran
  Fortran_MODULE_DIRECTORY "${CMAKE_Fortran_MODULE_DIRECTORY}")
target_include_directories(${PROJECT_NAME}.x PRIVATE
  "${CMAKE_Fortran_MODULE_DIRECTORY}"
  "${AMDKIIT_GENERATED_DIR}")
target_link_libraries(${PROJECT_NAME}.x PRIVATE
  amdkiit
  fortran_yaml_cpp
  amdkiit_deps)
target_compile_definitions(${PROJECT_NAME}.x PRIVATE VERSION="${PROJECT_VERSION}")

message(STATUS "Configured executable: ${PROJECT_NAME}.x")

