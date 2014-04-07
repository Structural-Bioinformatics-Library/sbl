cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif() 

find_package(ABSSS)

if ( ABSSS_FOUND )

  include(${ABSSS_USE_FILE}) 

  add_executable(test_directed_acyclic_graph.exe  
               test_directed_acyclic_graph.cpp)
  add_executable(test_directed_acyclic_graph_with_layers.exe  
   	       test_directed_acyclic_graph_with_layers.cpp)

  add_test(test_directed_acyclic_graph             test_directed_acyclic_graph.exe)
  add_test(test_directed_acyclic_graph_with_layers test_directed_acyclic_graph_with_layers.exe)

  include(CTest)

else()

  message(STATUS "This program requires the ABS Software Suite, and will not be compiled.")

endif()
