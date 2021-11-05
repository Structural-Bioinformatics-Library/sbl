cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS CGAL MPFR GMP Boost)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE})
  
  create_sbl_program(test_NN_linear_scan)
  create_sbl_program(test_ANN_metric_space_LAESA)
  create_sbl_program(test_ANN_metric_space_proximity_forest)
  #create_sbl_program(test_compare_linear_scan_to_proximity_forest)

  
  add_test(test_NN_linear_scan test_NN_linear_scan.exe)
  file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*txt")
  foreach(f ${TEST_DATA_SET})
    add_test(test_ANN_metric_space_LAESA_${f} test_ANN_metric_space_LAESA.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
    add_test(test_ANN_metric_space_proximity_forest_${f} test_ANN_metric_space_proximity_forest.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
    #add_test(test_compare_naive_to_proximity_forest_${f} test_compare_naive_to_proximity_forest.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
  endforeach()
  
  include(CTest)

endif()
