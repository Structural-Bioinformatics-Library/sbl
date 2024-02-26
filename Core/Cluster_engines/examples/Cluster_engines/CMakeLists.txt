set(SBL_USE_LIBS CGAL Boost)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if(SBL_INTEGRATION_TESTS)
    create_sbl_program(example_cluster_engine_k_means)
    create_sbl_program(example_cluster_engine_Morse_theory_based)
    create_sbl_program(example_cluster_engine_module_k_means)
    create_sbl_program(example_cluster_engine_module_MTB)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    file(GLOB TEST_DATA_SET RELATIVE "${DATA_DIR}" "${DATA_DIR}/*.txt")
    foreach(f ${TEST_DATA_SET})
      add_test(example_cluster_engine_k_means_${f}  example_cluster_engine_k_means.exe "${DATA_DIR}/${f}")
      add_test(example_cluster_engine_module_k_means_${f}  example_cluster_engine_module_k_means.exe "${DATA_DIR}/${f}" "4")
      add_test(example_cluster_engine_Morse_theory_based_${f}  example_cluster_engine_Morse_theory_based.exe "${DATA_DIR}/${f}" "10")
      add_test(example_cluster_engine_module_MTB_${f}  example_cluster_engine_module_MTB.exe "${DATA_DIR}/${f}" "4")
    endforeach()

  endif()
endif()
