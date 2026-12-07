find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_UNIT_TESTS)
    create_sbl_program(test_union_find_accessors)
    create_sbl_program(test_union_find_modifiers)
    create_sbl_program(test_union_find_algorithms)
    create_sbl_program(test_union_find_leaders)
    create_sbl_program(test_union_find_children)
    create_sbl_program(test_union_find_rewind)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    file(GLOB TEST_DATA_SET RELATIVE "${DATA_DIR}" "${DATA_DIR}/*")
    foreach(f ${TEST_DATA_SET})
      add_test(test_union_find_accessors_${f}  test_union_find_accessors.exe "${DATA_DIR}/${f}")
      add_test(test_union_find_modifiers_${f}  test_union_find_modifiers.exe "${DATA_DIR}/${f}")
      add_test(test_union_find_algorithms_${f} test_union_find_algorithms.exe "${DATA_DIR}/${f}")
      add_test(test_union_find_leaders_${f}    test_union_find_leaders.exe "${DATA_DIR}/${f}")
      add_test(test_union_find_children_${f}   test_union_find_children.exe "${DATA_DIR}/${f}")
      add_test(test_union_find_rewind_${f}     test_union_find_rewind.exe "${DATA_DIR}/${f}")
    endforeach()

  endif()
endif()
