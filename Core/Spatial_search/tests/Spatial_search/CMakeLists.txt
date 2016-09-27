cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS FLANN CGAL MPFR GMP Boost)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE})
  
  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(test_ANN_metric_space_LAESA)
    create_sbl_program(test_ANN_metric_space_proximity_forest)
    create_sbl_program(test_compare_naive_to_proximity_forest)

    
    file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*txt")
    foreach(f ${TEST_DATA_SET})
      add_test(test_ANN_metric_space_LAESA_${f} test_ANN_metric_space_LAESA.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(test_ANN_metric_space_proximity_forest_${f} test_ANN_metric_space_proximity_forest.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(test_compare_naive_to_proximity_forest_${f} test_compare_naive_to_proximity_forest.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
    endforeach()
    
    include(CTest)
  endif()

else()

  message(STATUS "This program requires the SBL library, and will not be compiled.")

endif()
