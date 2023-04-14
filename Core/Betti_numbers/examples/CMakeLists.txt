set(SBL_USE_LIBS CGAL MPFR GMP Boost)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if(SBL_INTEGRATION_TESTS)
    create_sbl_program(example_Betti_numbers_1)
    create_sbl_program(example_Betti_numbers_2_from_weighted_points)
    create_sbl_program(example_Betti_numbers_2_from_alpha_complex)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    file(GLOB TEST_DATA_SET RELATIVE "${DATA_DIR}" "${DATA_DIR}/*.txt")
    add_test(example_Betti_numbers_1 example_Betti_numbers_1.exe)
    foreach(f ${TEST_DATA_SET})
      add_test(example_Betti_numbers_2_from_weighted_points_${f} example_Betti_numbers_2_from_weighted_points.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(example_Betti_numbers_2_from_alpha_complex_${f} example_Betti_numbers_2_from_alpha_complex.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
    endforeach()

  endif()
endif()
