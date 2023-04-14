set(SBL_USE_LIBS CGAL MPFR GMP Boost cifpp)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})

  if(SBL_INTEGRATION_TESTS)
    create_sbl_program(example_alpha_complex_3_VMD_view)
    create_sbl_program(example_alpha_complex_3_serialize)
    create_sbl_program(example_fixed_alpha_complex_3_VMD_view)
    create_sbl_program(example_fixed_alpha_complex_3_serialize)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    file(GLOB TEST_DATA_SET RELATIVE "${DATA_DIR}" "${DATA_DIR}/*.txt")
    foreach(f ${TEST_DATA_SET})
      add_test(example_alpha_complex_3_VMD_view_${f} example_alpha_complex_3_VMD_view.exe "${DATA_DIR}/${f}" 1)
      add_test(example_alpha_complex_3_serialize_${f} example_alpha_complex_3_serialize.exe "${DATA_DIR}/${f}" 1)
      add_test(example_fixed_alpha_complex_3_VMD_view_${f} example_fixed_alpha_complex_3_VMD_view.exe "${DATA_DIR}/${f}")
      add_test(example_fixed_alpha_complex_3_serialize_${f} example_fixed_alpha_complex_3_serialize.exe "${DATA_DIR}/${f}")
    endforeach()

  endif()
endif()
