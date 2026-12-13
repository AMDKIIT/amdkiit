# Thin yaml-cpp Fortran bridge (Fortran-YAML). Not a configure-time clone.
add_library(fortran_yaml_cpp
  yaml_types.f90
  yaml.f90
  yaml.cpp)
set_target_properties(fortran_yaml_cpp PROPERTIES
  Fortran_MODULE_DIRECTORY "${CMAKE_Fortran_MODULE_DIRECTORY}"
  POSITION_INDEPENDENT_CODE ON)
target_include_directories(fortran_yaml_cpp PUBLIC
  "${CMAKE_Fortran_MODULE_DIRECTORY}")
target_link_libraries(fortran_yaml_cpp PUBLIC yaml-cpp::yaml-cpp)
target_link_libraries(amdkiit PUBLIC fortran_yaml_cpp)
add_dependencies(amdkiit fortran_yaml_cpp)
