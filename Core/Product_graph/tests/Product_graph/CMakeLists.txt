cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS Boost)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE})  
  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(test_vertex_product_graph)
    create_sbl_program(test_edge_product_graph)

    file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*edges.txt*")
    foreach(f ${TEST_DATA_SET})
      foreach(g ${TEST_DATA_SET})
	add_test(test_vertex_product_graph_${f}_${g} test_vertex_product_graph.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}" "${CMAKE_CURRENT_SOURCE_DIR}/data/${g}")
	add_test(test_edge_product_graph_${f}_${g} test_edge_product_graph.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}" "${CMAKE_CURRENT_SOURCE_DIR}/data/${g}")
      endforeach()
    endforeach()

    include(CTest)
  endif()

endif()
