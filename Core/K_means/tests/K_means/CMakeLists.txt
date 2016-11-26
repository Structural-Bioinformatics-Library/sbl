project( Kmeans)

CMAKE_MINIMUM_REQUIRED(VERSION 2.6)
add_definitions(-std=c++11)
set(SBL_USE_LIBS CGAL Boost)
find_package(SBL)

if ( SBL_FOUND )
  include(${SBL_USE_FILE})
  
  create_sbl_program(test_k_means_random)
  create_sbl_program(test_k_means_plus_plus)
  create_sbl_program(test_k_means_minimax)
  create_sbl_program(test_k_means_module)

  file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*")
  foreach(f ${TEST_DATA_SET})
    add_test(test_k_means_random_${f}  test_k_means_random.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
    add_test(test_k_means_plus_plus_${f}  test_k_means_plus_plus.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
    add_test(test_k_means_minimax_${f}  test_k_means_minimax.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")  
    add_test(test_k_means_module_${f}  test_k_means_module.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}" "4")  
  endforeach()
  
  include(CTest)
endif()
