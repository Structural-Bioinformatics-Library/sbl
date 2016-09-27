message(STATUS "Looking for FLANN library...")


if(NOT WIN32 AND NOT WIN34)
  include(${CMAKE_ROOT}/Modules/FindPkgConfig.cmake)
  pkg_search_module(FLANN flann)
endif()

if(NOT FLANN_FOUND)

  if(DEFINED $ENV{FLANN_DIR})
     set(FLANN_INCLUDE_DIRS $ENV{FLANN_DIR})
     set(FLANN_FOUND ON)
  else()
    if(DEFINED $ENV{FLANN_INC_DIR})
       set(FLANN_INCLUDE_DIRS $ENV{FLANN_DIR})
       set(FLANN_FOUND ON)
    endif()
  endif()

endif()

if(FLANN_FOUND)
  message(STATUS "FLANN library found: ${FLANN_INCLUDE_DIRS}")
  include_directories(${FLANN_INCLUDE_DIRS} ${FLANN_INCLUDE_DIRS}/..)
else()
  message(STATUS "This program requires the FLANN library, and will not be compiled.")
  set(SBL_WITH_FLANN OFF)
endif()
