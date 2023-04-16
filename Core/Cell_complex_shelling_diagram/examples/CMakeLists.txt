set(SBL_USE_LIBS CGAL MPFR GMP Boost cifpp)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})

  if(SBL_INTEGRATION_TESTS)
    create_sbl_program(example_cell_complex_shelling_diagram_for_alpha_complex_3)
    create_sbl_program(example_cell_complex_shelling_diagram_for_triangulation_2)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    file(GLOB TEST_DATA_SET RELATIVE "${DATA_DIR}" "${DATA_DIR}/*.txt")
    foreach(f ${TEST_DATA_SET})
      add_test(example_cell_complex_shelling_diagram_for_alpha_complex_3_${f} example_cell_complex_shelling_diagram_for_alpha_complex_3.exe "${DATA_DIR}/${f}")
      add_test(example_cell_complex_shelling_diagram_for_triangulation_2_${f} example_cell_complex_shelling_diagram_for_triangulation_2.exe "${DATA_DIR}/${f}")
    endforeach()

  endif()
endif()
