find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)
    create_sbl_program(example_union_find_default)
    create_sbl_program(example_union_find_contains)  
    create_sbl_program(example_union_find_contains_with_map)  
    create_sbl_program(example_union_find_specializes)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    file(GLOB TEST_DATA_SET RELATIVE "${DATA_DIR}" "${DATA_DIR}/*")
    add_test(example_union_find_contains_${f} example_union_find_contains.exe 3)
    add_test(example_union_find_contains_with_map_${f} example_union_find_contains_with_map.exe 3)
    add_test(example_union_find_specializes_${f} example_union_find_specializes.exe 3)
    foreach(f ${TEST_DATA_SET})
      add_test(example_union_find_default_${f} example_union_find_default.exe "${DATA_DIR}/${f}")
    endforeach()

  endif()
endif()
