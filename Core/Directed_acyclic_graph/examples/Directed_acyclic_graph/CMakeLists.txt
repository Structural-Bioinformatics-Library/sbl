cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(ABSSS)

if ( ABSSS_FOUND )

  include(${ABSSS_USE_FILE}) 

add_executable(example_directed_acyclic_graph.exe  example_directed_acyclic_graph.cpp)
add_executable(example_directed_acyclic_graph_with_layers.exe  example_directed_acyclic_graph_with_layers.cpp)

  target_link_libraries(example_directed_acyclic_graph.exe boost_serialization)
  target_link_libraries(example_directed_acyclic_graph_with_layers.exe boost_serialization)

else()

  message(STATUS "This program requires the ABS Software Suite, and will not be compiled.")

endif()
