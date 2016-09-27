cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL MPFR GMP Boost)
find_package(SBL)

if ( SBL_FOUND )

  include(${SBL_USE_FILE}) 

  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(test_module_simple)
    create_sbl_program(test_module_optional)
    create_sbl_program(test_module_with_file_loader)
    create_sbl_program(test_module_with_collection)

    add_test(test_module_simple test_module_simple.exe -n 6 -v)
    add_test(test_module_optional test_module_optional.exe --upper 6 --lower 4 --combinatorial -v)
    file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*")
    foreach(f ${TEST_DATA_SET})
      add_test(test_module_with_file_loader_${f} test_module_with_file_loader.exe -f "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}" -v)
      add_test(test_module_with_collection_${f} test_module_with_collection.exe -f "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}" -v)
    endforeach()

    include(CTest)
  endif()

endif()
