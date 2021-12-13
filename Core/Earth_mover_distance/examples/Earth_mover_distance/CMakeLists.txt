cmake_minimum_required(VERSION 3.12)

find_package(SBL)

set(SBL_USE_LIBS CGAL Boost MPFR GMP)
set(SBL_USE_OPT_LIBS LP_SOLVE)
if(SBL_FOUND)

  include(${SBL_USE_FILE})  

  message(${SBL_COMMON_LIBS})
  create_sbl_program(example_earth_mover_distance) 
  create_sbl_program(example_earth_mover_distance_with_connectivity_constraints)
  create_sbl_program(example_earth_mover_distance_connectivity_constraints_checker) 
  create_sbl_program(example_earth_mover_distance_module) 
  
endif()
