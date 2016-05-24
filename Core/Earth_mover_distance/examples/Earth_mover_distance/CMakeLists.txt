cmake_minimum_required(VERSION 2.6)

find_package(SBL)

set(SBL_USE_LIBS CGAL MPFR GMP Boost)
if(SBL_FOUND)

  include(${SBL_USE_FILE})  

  create_sbl_program(example_earth_mover_distance) 
  create_sbl_program(example_earth_mover_distance_with_connectivity_constraints) 

endif()
