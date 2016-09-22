message(STATUS "Looking for Eigen library...")


if(NOT WIN32 AND NOT WIN34)
  include(${CMAKE_ROOT}/Modules/FindPkgConfig.cmake)
  pkg_search_module(Eigen eigen3)
endif()

if(NOT Eigen_FOUND)

  if(DEFINED $ENV{EIGEN_DIR})
     set(EIGEN_INCLUDE_DIRS $ENV{EIGEN_DIR})
     set(Eigen_FOUND ON)
  else()
    if(DEFINED $ENV{EIGEN_INC_DIR})
       set(EIGEN_INCLUDE_DIRS $ENV{EIGEN_DIR})
       set(Eigen_FOUND ON)
    endif()
  endif()

endif()

if(Eigen_FOUND)
  message(STATUS "Eigen library found: ${EIGEN_INCLUDE_DIRS}")
  include_directories(${EIGEN_INCLUDE_DIRS} ${EIGEN_INCLUDE_DIRS}/..)
else()
  message(STATUS "This program requires the EIGEN library, and will not be compiled.")
  set(SBL_WITH_EIGEN OFF)
endif()
