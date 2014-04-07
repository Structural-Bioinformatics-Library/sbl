cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(ABSSS)
find_package(CGAL)

if ( CGAL_FOUND AND ABSSS_FOUND )

  include(${ABSSS_USE_FILE}) 
  include( ${CGAL_USE_FILE} ) 

  add_executable(test_spherical_kernel_extension_3.exe test_spherical_kernel_extension_3.cpp)
  add_test(test_spherical_kernel_extension_3  test_spherical_kernel_extension_3.exe)

  include(CTest)

else()

  message(STATUS "This program requires the CGAL library and the ABS Software Suite, and will not be compiled.")

endif()
