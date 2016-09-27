cmake_minimum_required(VERSION 2.6)

find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE})  

  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(test_union_find_accessors)
    create_sbl_program(test_union_find_modifiers)
    create_sbl_program(test_union_find_algorithms)
    create_sbl_program(test_union_find_leaders)
    create_sbl_program(test_union_find_children)
    create_sbl_program(test_union_find_rewind)

    file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*")
    foreach(f ${TEST_DATA_SET})
      add_test(test_union_find_accessors_${f}  test_union_find_accessors.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(test_union_find_modifiers_${f}  test_union_find_modifiers.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(test_union_find_algorithms_${f} test_union_find_algorithms.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")  
      add_test(test_union_find_leaders_${f}    test_union_find_leaders.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")  
      add_test(test_union_find_children_${f}   test_union_find_children.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")  
      add_test(test_union_find_rewind_${f}     test_union_find_rewind.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")  
    endforeach()

    include(CTest)
  endif()

endif()
