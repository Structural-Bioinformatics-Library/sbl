project( Kmeans)

CMAKE_MINIMUM_REQUIRED(VERSION 3.12)
#add_definitions(-std=c++11)
set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON) 

set(SBL_USE_LIBS CGAL Boost)
find_package(SBL)

if ( SBL_FOUND )
  include(${SBL_USE_FILE})
  
  create_sbl_program(test_cluster_engine_k_means)
  create_sbl_program(example_cluster_engine_Morse_theory_based)
  create_sbl_program(example_cluster_engine_module_k_means)
  create_sbl_program(example_cluster_engine_module_MTB)

  file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*")
  foreach(f ${TEST_DATA_SET})
    add_test(test_cluster_engine_k_means_${f}  test_cluster_engine_k_means.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
    add_test(test_cluster_engine_module_k_means_${f}  test_cluster_engine_module_k_means.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}" "4")  
    add_test(test_cluster_engine_Morse_theory_based_${f}  test_cluster_engine_Morse_theory_base.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
    add_test(test_cluster_engine_module_MTB_${f}  test_cluster_engine_module_MTB.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}" "4")  
  endforeach()
  
  include(CTest)
endif()
