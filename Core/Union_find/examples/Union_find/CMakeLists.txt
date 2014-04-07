cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(ABSSS)

if(ABSSS_FOUND)

  include(${ABSSS_USE_FILE})  

  add_executable(example_union_find_default.exe example_union_find_default.cpp)
  add_executable(example_union_find_contains.exe example_union_find_contains.cpp)  
  add_executable(example_union_find_contains_with_map.exe example_union_find_contains_with_map.cpp)  
  add_executable(example_union_find_specializes.exe example_union_find_specializes.cpp)  

else()

  message(STATUS "This program requires the ABS Software Suite, and will not be compiled.")

endif()
