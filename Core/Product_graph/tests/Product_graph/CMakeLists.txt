cmake_minimum_required(VERSION 2.6)

find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE})  
  create_sbl_program(example_vertex_product_graph)
  create_sbl_program(example_edge_product_graph)

endif()
