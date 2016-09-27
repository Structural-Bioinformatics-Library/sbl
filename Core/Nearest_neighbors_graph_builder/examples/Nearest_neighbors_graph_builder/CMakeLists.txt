cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL Eigen MPFR GMP Boost)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE})
  
  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(example_nearest_neighbors_graph_builder)
    create_sbl_program(example_nearest_neighbors_graph_builder_with_edge_weight)
    create_sbl_program(compute_mst_from_nng)
  endif()

else()

  message(STATUS "This program requires the SBL library, and will not be compiled.")

endif()
