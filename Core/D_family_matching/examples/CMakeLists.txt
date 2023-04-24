set(SBL_USE_LIBS Boost)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if(SBL_INTEGRATION_TESTS)
    create_sbl_program(example_rst_mst)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    add_test(example_rst_mst example_rst_mst.exe "${DATA_DIR}/cluster_1.txt" "${DATA_DIR}/cluster_2.txt")
  endif()

endif()
