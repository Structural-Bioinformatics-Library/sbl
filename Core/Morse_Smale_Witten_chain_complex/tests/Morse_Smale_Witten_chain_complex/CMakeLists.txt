cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL Eigen MPFR GMP Boost)
find_package(SBL)
if (SBL_FOUND)

  include( ${SBL_USE_FILE} )

  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(test_Morse_Smale_Witten_chain_complex)

    add_test(test_Morse_Smale_Witten_chain_complex test_Morse_Smale_Witten_chain_complex.exe)
    
    include(CTest)
  endif()

endif()

