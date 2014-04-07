cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(ABSSS)
if (ABSSS_FOUND)

  include( ${ABSSS_USE_FILE} )

   add_executable(example_Morse_theory_based_watershed_transform.exe example_Morse_theory_based_watershed_transform.cpp)

else()

  message(STATUS "This program requires the ABS Software Library, and will not be compiled.")

endif()

