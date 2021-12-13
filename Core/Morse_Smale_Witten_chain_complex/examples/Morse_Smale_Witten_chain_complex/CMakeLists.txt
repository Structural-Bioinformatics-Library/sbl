cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS CGAL Eigen MPFR GMP Boost)
find_package(SBL)
if (SBL_FOUND)

  include( ${SBL_USE_FILE} )

  create_sbl_program(example_Morse_Smale_Witten_chain_complex)

endif()

