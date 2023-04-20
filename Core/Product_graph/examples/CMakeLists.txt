set(SBL_USE_LIBS Boost)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)
    create_sbl_program(example_vertex_product_graph)
    create_sbl_program(example_edge_product_graph)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    file(GLOB TEST_DATA_SET RELATIVE "${DATA_DIR}" "${DATA_DIR}/*edges.txt*")
    foreach(f ${TEST_DATA_SET})
      foreach(g ${TEST_DATA_SET})
        add_test(example_vertex_product_graph_${f}_${g} example_vertex_product_graph.exe "${DATA_DIR}/${f}" "${DATA_DIR}/${g}")
        add_test(example_edge_product_graph_${f}_${g} example_edge_product_graph.exe "${DATA_DIR}/${f}" "${DATA_DIR}/${g}")
      endforeach()
    endforeach()

  endif()
endif()
