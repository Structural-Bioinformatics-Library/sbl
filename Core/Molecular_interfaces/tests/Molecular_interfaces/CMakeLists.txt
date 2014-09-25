cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE}) 

  create_sbl_program(test_molecular_interface_data_structures)
  create_sbl_program(test_molecular_interface_builder)

  file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*")
  foreach(f ${TEST_DATA_SET})
    add_test(test_molecular_interface_builder_${f} test_molecular_interface_builder.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}" AB C)
    add_test(test_molecular_interface_data_structures_${f} test_molecular_interface_data_structures.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}" AB C)
  end_foreach()

  include(CTest)

endif()
