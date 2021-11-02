cmake_minimum_required(VERSION 3.12)
# set(CMAKE_CXX_FLAGS "-std=c++1y")
set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON) 

set(SBL_USE_LIBS CGAL Eigen MPFR GMP Boost)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE})
  
  create_sbl_program(example_nearest_neighbors_graph_builder)
  create_sbl_program(example_nearest_neighbors_graph_builder_with_edge_weight)
  create_sbl_program(example_compute_mst_from_nng)

endif()
