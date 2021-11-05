cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS Boost)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE}) 

  create_sbl_program(example_directed_acyclic_graph)
  create_sbl_program(example_directed_acyclic_graph_dot)
  create_sbl_program(example_directed_acyclic_graph_serialize)
  create_sbl_program(example_directed_acyclic_graph_partially_ordered_set)
  create_sbl_program(example_directed_acyclic_graph_with_layers_partially_ordered_set)

endif()
