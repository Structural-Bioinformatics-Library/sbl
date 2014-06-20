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
  link_directories(${SBL_DIR}/Applications/Landscape_explorer/src/BLN_cfortran)

  include_directories(.)
  include_directories(/usr/include/eigen3)

  add_definitions(-Df2cFortran)
  add_definitions(-DBLN_DIMENSION=207)
  enable_language(Fortran)
  add_library(BLN STATIC BLN_cfortran/intcoords.f90 BLN_cfortran/BLN0.f90 BLN_cfortran/dprand.f) 
  add_library (Optimizer STATIC optimization/Unconstrained_optimizer.cpp) 
  target_link_libraries(Optimizer BLN) 

#IPOPT
  include_directories($ENV{IPOPT_ROOT}/include)
  link_directories($ENV{IPOPT_ROOT}/lib)
  link_directories(/usr/local/lib)

  add_executable(sbl-transition-graph-generator.exe sbl-transition-graph-generator.cpp)
  target_link_libraries(sbl-transition-graph-generator.exe ${SBL_COMMON_LIBS} BLN Optimizer ipopt dl coinhsl lapack blas m boost_system boost_filesystem)


else()

  message(STATUS "This program requires the CGAL and SBL libraries, and will not be compiled.")

endif()

