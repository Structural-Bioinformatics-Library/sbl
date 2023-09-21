set(SBL_USE_LIBS CGAL  Boost Eigen)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)
    create_sbl_program(example_RMSD_cartesian_3)
    create_sbl_program(example_least_RMSD_cartesian)
    create_sbl_program(example_angular_distance)
    create_sbl_program(example_squared_RMSD_internal_distance)
    create_sbl_program(example_external_distance)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    add_test(example_RMSD_cartesian_3 example_RMSD_cartesian_3.exe "${DATA_DIR}/p1.txt" "${DATA_DIR}/p2.txt")
    add_test(example_least_RMSD_cartesian example_least_RMSD_cartesian.exe "${DATA_DIR}/p1.txt" "${DATA_DIR}/p2.txt")
    add_test(example_angular_distance example_angular_distance.exe "${DATA_DIR}/p1.txt" "${DATA_DIR}/p2.txt")
    add_test(example_squared_RMSD_internal_distance example_squared_RMSD_internal_distance.exe "${DATA_DIR}/p1.txt" "${DATA_DIR}/p2.txt")
    #example_external_distance is not added as a test since it relies on the presence of sbl-conf-distance.exe for which the presence cannot be guaranteed (installation required)
  endif()
endif()
