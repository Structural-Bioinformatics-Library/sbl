cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(CGAL)
find_package(SBL)



set(SBL_WITH_BLN ON)
set(SBL_WITH_IPOPT ON)



## include dirs for Eigen
include(${CMAKE_ROOT}/Modules/FindPkgConfig.cmake)
pkg_search_module(EIGEN eigen2 eigen3)
if ( CGAL_FOUND AND SBL_FOUND AND EIGEN_FOUND)

  include( ${CGAL_USE_FILE} )
  include( ${SBL_USE_FILE} )

  include_directories(${EIGEN_INCLUDE_DIRS})
  include_directories(.)
#  include_directories($ENV{IPOPT_ROOT}/include)
#  link_directories($ENV{IPOPT_ROOT}/lib)

  add_executable(test.exe test.cpp)
   target_link_libraries(test.exe ${SBL_COMMON_LIBS})
#  target_link_libraries(test.exe ${SBL_COMMON_LIBS} ipopt dl coinhsl lapack blas m)

#  add_executable(sbl-transition-graph-generator.exe sbl-transition-graph-generator.cpp)
#  target_link_libraries(sbl-transition-graph-generator.exe
#  ${SBL_COMMON_LIBS} eigen3 ipopt dl coinhsl lapack blas m)


else()

  message(STATUS "This program requires the CGAL and SBL libraries, and will not be compiled.")

endif()

