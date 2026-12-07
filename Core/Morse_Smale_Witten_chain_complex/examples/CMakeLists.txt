set(SBL_USE_LIBS CGAL Eigen MPFR GMP Boost)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)
  create_sbl_program(example_Morse_Smale_Witten_chain_complex)

  add_test(example_Morse_Smale_Witten_chain_complex example_Morse_Smale_Witten_chain_complex.exe)

  endif()
endif()

