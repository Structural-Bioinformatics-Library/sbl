cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif() 

find_package(ABSSS)

if(ABSSS_FOUND)

  include(${ABSSS_USE_FILE})  

  add_executable(test_union_find_accessors.exe  test_union_find_accessors.cpp)
  add_executable(test_union_find_modifiers.exe  test_union_find_modifiers.cpp)
  add_executable(test_union_find_operations.exe test_union_find_operations.cpp)  
  add_executable(test_union_find_algorithms.exe test_union_find_algorithms.cpp)  
  add_executable(test_union_find_leaders.exe    test_union_find_leaders.cpp)  
  add_executable(test_union_find_children.exe   test_union_find_children.cpp)  
  add_executable(test_union_find_rewind.exe     test_union_find_rewind.cpp)  

  add_test(test_union_find_accessors  test_union_find_accessors.exe)
  add_test(test_union_find_modifiers  test_union_find_modifiers.exe)
  add_test(test_union_find_operations test_union_find_operations.exe)  
  add_test(test_union_find_algorithms test_union_find_algorithms.exe)  
  add_test(test_union_find_leaders    test_union_find_leaders.exe)  
  add_test(test_union_find_children   test_union_find_children.exe)  
  add_test(test_union_find_rewind     test_union_find_rewind.exe)  

  include(CTest)

else()

  message(STATUS "This program requires the ABS Software Suite, and will not be compiled.")

endif()
