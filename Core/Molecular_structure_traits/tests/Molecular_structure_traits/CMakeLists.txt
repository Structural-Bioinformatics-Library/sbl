cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(ABSSS)
find_package(CGAL)

if ( CGAL_FOUND AND ABSSS_FOUND )

  include(${ABSSS_USE_FILE}) 
  include(${CGAL_USE_FILE}) 

  add_executable(test_molecular_structure_traits.exe
		 test_molecular_structure_traits.cpp)

  add_test(test_molecular_structure_traits test_molecular_structure_traits.exe)

include(CTest)

else()

  message(STATUS "This program requires the CGAL and the ESBTL libraries, and the ABS Software Suite, and will not be compiled.")

endif()
