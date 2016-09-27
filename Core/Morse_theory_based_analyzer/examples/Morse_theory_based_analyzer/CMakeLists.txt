cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL Eigen MPFR GMP Boost)
find_package(SBL)
if (SBL_FOUND)

  include( ${SBL_USE_FILE} )

  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(example_Morse_theory_based_analyzer)
    create_sbl_program(example_Morse_theory_based_analyzer_WG)
    create_sbl_program(example_Morse_theory_based_analyzer_VWG)
    create_sbl_program(example_Morse_theory_based_analyzer_NNG)
  endif()
  
endif()

