set(SBL_USE_LIBS CGAL Eigen MPFR GMP Boost)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)

    create_sbl_program(test_Morse_theory_based_analyzer_tetrahedron)
    create_sbl_program(test_Morse_theory_based_analyzer_triangle)
    create_sbl_program(test_Morse_theory_based_analyzer)
    create_sbl_program(test_Morse_theory_based_analyzer_with_all_persistences)

    add_test(test_Morse_theory_based_analyzer_tetrahedron test_Morse_theory_based_analyzer_tetrahedron.exe)
    add_test(test_Morse_theory_based_analyzer_triangle test_Morse_theory_based_analyzer_triangle.exe)
    add_test(test_Morse_theory_based_analyzer test_Morse_theory_based_analyzer.exe)
    add_test(test_Morse_theory_based_analyzer_with_all_persistences test_Morse_theory_based_analyzer_with_all_persistences.exe)
  
endif()

