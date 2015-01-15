cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL MPFR GMP Boost)
find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})  
  create_sbl_program(example_alpha_complex_3_VMD_draw)
  create_sbl_program(example_alpha_complex_3_serialize)

endif()
