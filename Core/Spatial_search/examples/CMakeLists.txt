set(SBL_USE_LIBS CGAL MPFR GMP Boost)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)
    create_sbl_program(example_NN_linear_scan)
    create_sbl_program(example_NN_metric_tree)
    create_sbl_program(example_ANN_metric_space_LAESA)
    create_sbl_program(example_ANN_metric_space_proximity_forest)
    create_sbl_program(example_compare_exact_searches)
    #create_sbl_program(example_compare_naive_to_proximity_forest)

    add_test(example_NN_linear_scan example_NN_linear_scan.exe)
    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    file(GLOB TEST_DATA_SET RELATIVE "${DATA_DIR}" "${DATA_DIR}/*.txt")
    foreach(f ${TEST_DATA_SET})
      add_test(example_ANN_metric_space_LAESA_${f} example_ANN_metric_space_LAESA.exe "${DATA_DIR}/${f}")
      add_test(example_ANN_metric_space_proximity_forest_${f} example_ANN_metric_space_proximity_forest.exe "${DATA_DIR}/${f}")
      #add_test(example_compare_naive_to_proximity_forest_${f} example_compare_naive_to_proximity_forest.exe "${DATA_DIR}/${f}")
    endforeach()

  endif()
endif()

