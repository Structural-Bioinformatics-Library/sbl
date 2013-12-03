cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

include_directories (../../include)  
include_directories (../../../../ABS-core/Union_find/include)

add_executable(example_knn_for_metric_space.exe example_knn_for_metric_space.cpp)
add_executable(example_distance_with_union_find.exe example_distance_with_union_find.cpp)
