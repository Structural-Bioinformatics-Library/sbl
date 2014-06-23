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

  include_directories(${SBL_DIR}/Applications/Landscape_explorer/src)

  include_directories(.)
  include_directories(/usr/include/eigen3)


#IPOPT
  include_directories($ENV{IPOPT_ROOT}/include)
  link_directories($ENV{IPOPT_ROOT}/lib)
  link_directories(/usr/local/lib)

  add_executable(sbl-compute-betti-numbers.exe sbl-compute-betti-numbers.cpp)
  target_link_libraries(sbl-compute-betti-numbers.exe ${SBL_COMMON_LIBS} boost_system boost_filesystem)


else()

  message(STATUS "This program requires the CGAL and SBL libraries, and will not be compiled.")

endif()

