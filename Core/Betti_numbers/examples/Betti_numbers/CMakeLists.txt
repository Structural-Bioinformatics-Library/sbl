cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL MPFR GMP Boost)
find_package(SBL)
if (SBL_FOUND)

  include(${SBL_USE_FILE})  

  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(example_Betti_numbers_1)
    create_sbl_program(example_Betti_numbers_2_from_weighted_points)
    create_sbl_program(example_Betti_numbers_2_from_alpha_complex)
  endif()

endif()
