set(SBL_USE_LIBS CGAL Eigen MPFR GMP Boost)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)
    create_sbl_program(example_Morse_theory_based_analyzer)
    create_sbl_program(example_Morse_theory_based_analyzer_WG)
    create_sbl_program(example_Morse_theory_based_analyzer_VWG)
    create_sbl_program(example_Morse_theory_based_analyzer_NNG)
    create_sbl_program(example_Morse_theory_based_analyzer_tetrahedron)
    create_sbl_program(example_Morse_theory_based_analyzer_triangle)
    create_sbl_program(example_Morse_theory_based_analyzer_with_all_persistences)

    add_test(example_Morse_theory_based_analyzer_tetrahedron example_Morse_theory_based_analyzer_tetrahedron.exe)
    add_test(example_Morse_theory_based_analyzer_triangle example_Morse_theory_based_analyzer_triangle.exe)
    add_test(example_Morse_theory_based_analyzer example_Morse_theory_based_analyzer.exe)
    add_test(example_Morse_theory_based_analyzer_with_all_persistences example_Morse_theory_based_analyzer_with_all_persistences.exe)

  endif()
endif()
