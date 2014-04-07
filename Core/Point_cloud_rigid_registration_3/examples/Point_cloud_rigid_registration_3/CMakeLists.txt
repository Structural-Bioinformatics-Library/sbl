cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

include(${CMAKE_ROOT}/Modules/FindPkgConfig.cmake)
pkg_search_module(EIGEN eigen2 eigen3)

find_package(ABSSS)
find_package(CGAL)

if(CGAL_FOUND AND ABSSS_FOUND AND EIGEN_FOUND)

  include(${ABSSS_USE_FILE})  
  include( ${CGAL_USE_FILE} )

  include_directories(${EIGEN_INCLUDE_DIRS})

  add_executable(example_point_cloud_rigid_registration_3.exe 
  		 example_point_cloud_rigid_registration_3.cpp)

else()

  message(STATUS "This program requires the EIGEN and CGAL libraries, and the ABS Software Suite, and will not be compiled.")

endif()
