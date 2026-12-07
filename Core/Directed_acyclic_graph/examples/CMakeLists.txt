set(SBL_USE_LIBS CGAL Boost)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if(SBL_INTEGRATION_TESTS)
    create_sbl_program(example_directed_acyclic_graph)
    create_sbl_program(example_directed_acyclic_graph_dot)
    create_sbl_program(example_directed_acyclic_graph_serialize)
    create_sbl_program(example_directed_acyclic_graph_partially_ordered_set)
    create_sbl_program(example_directed_acyclic_graph_with_layers_partially_ordered_set)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    file(GLOB EXAMPLE_DATA_SET_VERTICES RELATIVE "${DATA_DIR}" "${DATA_DIR}/*vertices.txt")
    foreach(f ${EXAMPLE_DATA_SET_VERTICES})
      add_test(example_directed_acyclic_graph_partially_ordered_set_${f} example_directed_acyclic_graph_partially_ordered_set.exe ${DATA_DIR}/${f})
      add_test(example_directed_acyclic_graph_with_layers_partially_ordered_set_${f} example_directed_acyclic_graph_with_layers_partially_ordered_set.exe ${DATA_DIR}/${f})
    endforeach()

    file(GLOB EXAMPLE_DATA_SET_EDGES RELATIVE "${DATA_DIR}" "${DATA_DIR}/*edges.txt")
    foreach(f ${EXAMPLE_DATA_SET_EDGES})
      add_test(example_directed_acyclic_graph_${f} example_directed_acyclic_graph.exe ${DATA_DIR}/${f})
      add_test(example_directed_acyclic_graph_dot_${f} example_directed_acyclic_graph_dot.exe ${DATA_DIR}/${f})
      add_test(example_directed_acyclic_graph_serialize_${f} example_directed_acyclic_graph_serialize.exe ${DATA_DIR}/${f})
    endforeach()

  endif()
endif()
