cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS CGAL MPFR GMP Boost)
set(SBL_USE_OPT_LIBS MPFI)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE}) 

  create_sbl_program(example_union_of_balls_surface_volume_3)
  create_sbl_program(example_union_of_balls_surface_volume_3_serialize)
  create_sbl_program(example_union_of_balls_surface_volume_3_module)

endif()
