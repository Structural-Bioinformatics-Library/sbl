cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

include_directories (../../include ./)  

add_executable(test_subgraphs_finder.exe test_subgraphs_finder.cpp) 

add_test(test_subgraphs_finder test_subgraphs_finder.exe)

include(CTest)
