set(SBL_USE_LIBS CGAL MPFR GMP Boost cifpp Eigen)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)

    create_sbl_program(example_molecular_primitive_internal_coordinates)
    create_sbl_program(example_molecular_cartesian_coordinates)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    file(GLOB TEST_DATA_SET RELATIVE "${DATA_DIR}" "${DATA_DIR}/*.pdb")
    foreach(f ${TEST_DATA_SET})
      add_test(example_molecular_primitive_internal_coordinates_${f} example_molecular_primitive_internal_coordinates.exe "${DATA_DIR}/${f}")
      add_test(example_molecular_cartesian_coordinates_${f} example_molecular_cartesian_coordinates.exe "${DATA_DIR}/${f}")
    endforeach()

  endif()
endif()
