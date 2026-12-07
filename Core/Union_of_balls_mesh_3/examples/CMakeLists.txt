set(SBL_USE_LIBS CGAL MPFR GMP Boost cifpp)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)
    create_sbl_program(example_union_of_balls_mesh_3)
    create_sbl_program(example_union_of_balls_mesh_3_module)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    file(GLOB TEST_DATA_SET RELATIVE "${DATA_DIR}" "${DATA_DIR}/*")
    foreach(f ${TEST_DATA_SET})
      add_test(example_union_of_balls_mesh_3_${f} example_union_of_balls_mesh_3.exe "${DATA_DIR}/${f}")
    endforeach()

  endif()
endif()
