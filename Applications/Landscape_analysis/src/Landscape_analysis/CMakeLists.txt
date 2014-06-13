cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(CGAL)
find_package(SBL)

## include dirs for Eigen
include(${CMAKE_ROOT}/Modules/FindPkgConfig.cmake)
pkg_search_module(EIGEN eigen2 eigen3)
if ( CGAL_FOUND AND SBL_FOUND AND EIGEN_FOUND)

  include( ${CGAL_USE_FILE} )
  include( ${SBL_USE_FILE} )

  include_directories(${EIGEN_INCLUDE_DIRS})
  include_directories(.)

  add_executable(sbl-landscape-analyser.exe sbl-landscape-analyser.cpp)


  target_link_libraries(sbl-landscape-analyser.exe ${SBL_COMMON_LIBS})


else()

  message(STATUS "This program requires the CGAL, SBL and Eigen libraries, and will not be compiled.")

endif()

