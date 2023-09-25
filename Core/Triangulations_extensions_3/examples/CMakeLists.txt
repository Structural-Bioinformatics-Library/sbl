set(SBL_USE_LIBS CGAL MPFR GMP Boost)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)
    create_sbl_program(example_triangulation_extension_3)
    create_sbl_program(example_triangulation_3_serialize)
    create_sbl_program(example_triangulation_3_VMD_view)
    create_sbl_program(example_Delaunay_triangulation_extension_3)
    create_sbl_program(example_regular_triangulation_3_VMD_view)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    file(GLOB TEST_DATA_SET_POINTS RELATIVE "${DATA_DIR}" "${DATA_DIR}/*points.txt")
    foreach(f ${TEST_DATA_SET_POINTS})
      add_test(example_triangulation_extension_3_${f} example_triangulation_extension_3.exe "${DATA_DIR}/${f}")
      add_test(example_triangulation_3_serialize_${f} example_triangulation_3_serialize.exe "${DATA_DIR}/${f}")
      add_test(example_triangulation_3_VMD_view_${f} example_triangulation_3_VMD_view.exe "${DATA_DIR}/${f}")
      add_test(example_Delaunay_triangulation_extension_3_${f} example_Delaunay_triangulation_extension_3.exe "${DATA_DIR}/${f}")
    endforeach()

    file(GLOB TEST_DATA_SET_SPHERES RELATIVE "${DATA_DIR}" "${DATA_DIR}/*spheres.txt")
    foreach(f ${TEST_DATA_SET_SPHERES})
      add_test(example_regular_triangulation_3_VMD_view_${f} example_regular_triangulation_3_VMD_view.exe "${DATA_DIR}/${f}")
    endforeach()

  endif()
endif()
