cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(ABSSS)

if (ABSSS_FOUND)

  include( ${ABSSS_USE_FILE} )
  
  add_executable(example_nearest_neighbors_graph_builder.exe example_nearest_neighbors_graph_builder.cpp)
  add_executable(example_nearest_neighbors_graph_builder_with_edge_weight.exe example_nearest_neighbors_graph_builder_with_edge_weight.cpp)

else()

  message(STATUS "This program requires the ABS Software Suite libraries, and will not be compiled.")

endif()

