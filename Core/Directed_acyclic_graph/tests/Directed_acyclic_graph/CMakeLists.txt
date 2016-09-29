cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS Boost)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE}) 

  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(test_directed_acyclic_graph)
    create_sbl_program(test_directed_acyclic_graph_dot)
    create_sbl_program(test_directed_acyclic_graph_serialize)
    create_sbl_program(test_directed_acyclic_graph_partially_ordered_set)
    create_sbl_program(test_directed_acyclic_graph_with_layers_partially_ordered_set)

    file(GLOB TEST_DATA_SET_VERTICES RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*vertices.txt")
    foreach(f ${TEST_DATA_SET_VERTICES})
      add_test(test_directed_acyclic_graph_partially_ordered_set_${f} test_directed_acyclic_graph_partially_ordered_set.exe ${CMAKE_CURRENT_SOURCE_DIR}/data/${f})
      add_test(test_directed_acyclic_graph_with_layers_partially_ordered_set_${f} test_directed_acyclic_graph_with_layers_partially_ordered_set.exe ${CMAKE_CURRENT_SOURCE_DIR}/data/${f})
    endforeach()

    file(GLOB TEST_DATA_SET_EDGES RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*edges.txt")
    foreach(f ${TEST_DATA_SET_EDGES})
      add_test(test_directed_acyclic_graph_${f} test_directed_acyclic_graph.exe ${CMAKE_CURRENT_SOURCE_DIR}/data/${f})
      add_test(test_directed_acyclic_graph_dot_${f} test_directed_acyclic_graph_dot.exe ${CMAKE_CURRENT_SOURCE_DIR}/data/${f})
      add_test(test_directed_acyclic_graph_serialize_${f} test_directed_acyclic_graph_serialize.exe ${CMAKE_CURRENT_SOURCE_DIR}/data/${f})
    endforeach()

    include(CTest)
  endif()


endif()
