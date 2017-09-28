message(STATUS "Looking for Eigen library...")

#find_package(Eigen3)

if(NOT Eigen_FOUND)
  if(NOT WIN32 AND NOT WIN34)
    include(${CMAKE_ROOT}/Modules/FindPkgConfig.cmake)
    pkg_search_module(Eigen eigen3)
  endif()
endif()



#if(Eigen3_FOUND)
#     set(Eigen_FOUND ON)
#endif()

if(NOT Eigen_FOUND)

  if(EXISTS $ENV{EIGEN_DIR})
     set(EIGEN_INCLUDE_DIRS $ENV{EIGEN_DIR})
     set(Eigen_FOUND ON)
  else()
    if(EXISTS $ENV{EIGEN_INC_DIR})
       set(EIGEN_INCLUDE_DIRS $ENV{EIGEN_DIR})
       set(Eigen_FOUND ON)
    endif()
  endif()

else()
  #set(EIGEN_INCLUDE_DIRS ${EIGEN3_INCLUDE_DIR})
  set(EIGEN_INCLUDE_DIRS ${Eigen_INCLUDE_DIRS})
endif()


if(Eigen_FOUND)
    message(STATUS "Eigen library found : ${EIGEN_INCLUDE_DIRS}")
  include_directories(${EIGEN_INCLUDE_DIRS} ${EIGEN_INCLUDE_DIRS}/..)
else()
  set(SBL_WITH_EIGEN OFF)
endif()
