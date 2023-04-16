set(SBL_USE_LIBS CGAL MPFR GMP Boost)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})

  if(SBL_UNIT_TESTS)
    create_sbl_program(test_cell_complex_shelling_diagram_for_triangulation_2)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    file(GLOB TEST_DATA_SET RELATIVE "${DATA_DIR}" "${DATA_DIR}/*.txt")
    foreach(f ${TEST_DATA_SET})
      add_test(test_cell_complex_shelling_diagram_for_triangulation_2_${f} test_cell_complex_shelling_diagram_for_triangulation_2.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
    endforeach()

  endif()
endif()
