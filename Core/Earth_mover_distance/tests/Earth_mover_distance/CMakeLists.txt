cmake_minimum_required(VERSION 2.6)

find_package(SBL)

set(SBL_USE_LIBS LP_SOLVE CGAL MPFR GMP Boost)
if(SBL_FOUND)

  include(${SBL_USE_FILE})  

  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(test_earth_mover_distance) 
    create_sbl_program(test_earth_mover_distance_with_connectivity_constraints)
    create_sbl_program(test_earth_mover_distance_connectivity_constraints_checker) 
    create_sbl_program(test_earth_mover_distance_module) 

    include(CTest)
  endif()
  
endif()
