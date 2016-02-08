cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})  
  include_directories(${CMAKE_CURRENT_SOURCE_DIR})
  create_sbl_program(example_molecular_potential_energy)

  add_library(GradientBase STATIC Molecular_potential_energy.C Molecular_internal_coordinates.C Molecular_force_fields_parameters_BLN.C Conformation_traits_BLN.C)
  add_executable(test.exe test.c Molecular_internal_coordinates.C)
  target_link_libraries(test.exe GradientBase m)
  
  #add_executable(gradient.exe mymain.c adBuffer.c adStack.c allDiff_b.c)
  #target_link_libraries(gradient.exe m GradientBase)
  
endif()
