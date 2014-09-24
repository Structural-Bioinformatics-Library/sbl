cmake_minimum_required(VERSION 2.6)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE}) 

  create_sbl_program(test_directed_acyclic_graph)
  create_sabl_program(test_directed_acyclic_graph_with_layers)

  add_test(test_directed_acyclic_graph             test_directed_acyclic_graph.exe)
  add_test(test_directed_acyclic_graph_with_layers test_directed_acyclic_graph_with_layers.exe)

  include(CTest)

endif()
