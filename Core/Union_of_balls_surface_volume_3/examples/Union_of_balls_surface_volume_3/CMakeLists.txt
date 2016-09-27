cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL MPFI MPFR GMP Boost)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE}) 

  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(example_union_of_balls_surface_volume_3)
    create_sbl_program(example_union_of_balls_surface_volume_3_serialize)
    create_sbl_program(example_union_of_balls_surface_volume_3_module)

  endif()
endif()
