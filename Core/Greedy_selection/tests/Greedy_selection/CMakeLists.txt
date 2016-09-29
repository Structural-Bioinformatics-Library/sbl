cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS Boost)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE})  

  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(test_greedy_selection)
    create_sbl_program(test_greedy_selection_incremental)

    file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*")
    foreach(f ${TEST_DATA_SET})
      add_test(test_greedy_selection_${f} test_greedy_selection.exe ${CMAKE_CURRENT_SOURCE_DIR}/data/${f})
      add_test(test_greedy_selection_incremental_${f} test_greedy_selection_incremental.exe ${CMAKE_CURRENT_SOURCE_DIR}/data/${f})
    endforeach()

    include(CTest)
    endif()
endif()
