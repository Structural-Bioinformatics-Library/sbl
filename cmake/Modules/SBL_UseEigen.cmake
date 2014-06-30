

include(${CMAKE_ROOT}/Modules/FindPkgConfig.cmake)
pkg_search_module(EIGEN eigen2 eigen3)

if(EIGEN_FOUND)
  include_directories(${EIGEN_INCLUDE_DIRS})
else()
  message(STATUS "This program requires the EIGEN library, and will not be compiled.")
  set(SBL_WITH_EIGEN OFF)
endif()