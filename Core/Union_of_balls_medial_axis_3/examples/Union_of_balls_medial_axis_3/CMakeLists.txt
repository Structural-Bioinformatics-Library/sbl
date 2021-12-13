cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS CGAL MPFR GMP Boost)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE})  

  create_sbl_program(example_union_of_balls_medial_axis_3_builder)
  create_sbl_program(example_union_of_balls_medial_axis_3_VMD_view)

endif()
