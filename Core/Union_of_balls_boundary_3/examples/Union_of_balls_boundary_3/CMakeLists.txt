set(SBL_USE_LIBS CGAL MPFR GMP Boost cifpp)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)
    create_sbl_program(example_union_of_balls_boundary_3_builder)
    create_sbl_program(example_union_of_balls_boundary_3_VMD_view)
    create_sbl_program(example_union_of_balls_boundary_3_module)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    file(GLOB TEST_DATA_SET_TXT RELATIVE "${DATA_DIR}" "${DATA_DIR}/*.txt")
    foreach(f ${TEST_DATA_SET_TXT})
      add_test(example_union_of_balls_boundary_3_builder_${f} example_union_of_balls_boundary_3_builder.exe "${DATA_DIR}/${f}")
      add_test(example_union_of_balls_boundary_3_VMD_view_${f} example_union_of_balls_boundary_3_VMD_view.exe "${DATA_DIR}/${f}")
    endforeach()

    file(GLOB TEST_DATA_SET_PDB RELATIVE "${DATA_DIR}" "${DATA_DIR}/*.pdb")
    foreach(f ${TEST_DATA_SET_PDB})
      add_test(example_union_of_balls_boundary_3_module_${f} example_union_of_balls_boundary_3_module.exe "${DATA_DIR}/${f}")
    endforeach()

  endif()
endif()
