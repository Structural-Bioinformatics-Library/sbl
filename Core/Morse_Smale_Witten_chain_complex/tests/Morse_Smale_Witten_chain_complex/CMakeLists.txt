cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS CGAL Eigen MPFR GMP Boost)
find_package(SBL)
if (SBL_FOUND)

  include( ${SBL_USE_FILE} )

  create_sbl_program(test_Morse_Smale_Witten_chain_complex)

  add_test(test_Morse_Smale_Witten_chain_complex test_Morse_Smale_Witten_chain_complex.exe)
  
  include(CTest)

endif()

