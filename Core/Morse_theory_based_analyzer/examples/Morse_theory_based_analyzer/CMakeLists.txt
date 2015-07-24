cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL Eigen MPFR GMP Boost)
find_package(SBL)
if (SBL_FOUND)

  include( ${SBL_USE_FILE} )

  create_sbl_program(example_Morse_theory_based_analyzer_tetrahedron)
  create_sbl_program(example_Morse_theory_based_analyzer_triangle)
  create_sbl_program(example_Morse_theory_based_analyzer)
  create_sbl_program(example_Morse_theory_based_analyzer_with_all_persistences)

endif()

