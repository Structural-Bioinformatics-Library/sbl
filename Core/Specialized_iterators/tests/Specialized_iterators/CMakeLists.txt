cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(ABSSS)

if ( ABSSS_FOUND )

  include(${ABSSS_USE_FILE}) 

  add_executable(test_container_of_containers_iterator.exe test_container_of_containers_iterator.cpp)  

  add_test(test_container_of_containers_iterator           test_container_of_containers_iterator.exe)

  include(CTest)

else()

  message(STATUS "This program requires the ABS Software Suite, and will not be compiled.")

endif()
