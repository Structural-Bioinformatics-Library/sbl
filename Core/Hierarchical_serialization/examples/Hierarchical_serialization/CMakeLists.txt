cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(ABSSS)

if (ABSSS_FOUND)

  include(${ABSSS_USE_FILE}) 

  add_executable(test_in.exe test_in.cpp)
  add_executable(test_out.exe test_out.cpp)

  target_link_libraries(test_in.exe boost_serialization)
  target_link_libraries(test_out.exe boost_serialization)

else()

  message(STATUS "This program requires the ABS Software Suite, and will not be compiled.")

endif()
