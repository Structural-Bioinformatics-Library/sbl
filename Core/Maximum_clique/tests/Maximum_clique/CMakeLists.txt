cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS Boost)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE})  

  create_sbl_program(test_maximum_clique_finder)
  
  file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*")
  foreach(f ${TEST_DATA_SET})
    add_test(test_maximum_clique_finder_${f} test_maximum_clique_finder.exe ${CMAKE_CURRENT_SOURCE_DIR}/data/${f})
  endforeach()

  include(CTest)

endif()
