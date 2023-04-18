set(SBL_USE_LIBS CGAL MPFR GMP Boost)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_UNIT_TESTS)
    create_sbl_program(test_module_simple)
    create_sbl_program(test_module_optional)
    create_sbl_program(test_module_with_file_loader)
    create_sbl_program(test_module_with_collection)

    add_test(test_module_simple test_module_simple.exe -n 6 -v)
    add_test(test_module_optional test_module_optional.exe --upper 6 --lower 4 --combinatorial -v)
    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    file(GLOB TEST_DATA_SET RELATIVE "${DATA_DIR}" "${DATA_DIR}/*")
    foreach(f ${TEST_DATA_SET})
      add_test(test_module_with_file_loader_${f} test_module_with_file_loader.exe -f "${DATA_DIR}/${f}" -v)
      add_test(test_module_with_collection_${f} test_module_with_collection.exe -f "${DATA_DIR}/${f}" -v)
    endforeach()

    endif()
endif()
