#This modules tries to find SBL
# Once done this will define
#
#  SBL_FOUND - Set to true when SBL is found.
#  SBL_USE_FILE - CMake file to use SBL.
# 

#set the version number to add to all applications

if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/VERSION) 
   file (STRINGS ${CMAKE_CURRENT_SOURCE_DIR}/VERSION SBL_VERSION)
else()
   set(SBL_VERSION "\"1.0.0\"")
endif()

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
message(STATUS "Building in ${CMAKE_BUILD_TYPE} mode...")

if(EXISTS ${SBL_DIR}/cmake/Modules/SBLConfig.h.in)
  configure_file ("${SBL_DIR}/cmake/Modules/SBLConfig.h.in" "${PROJECT_BINARY_DIR}/SBLConfig.h")
else()
  if(EXISTS ${SBL_DIR}/share/cmake/Modules/SBLConfig.h.in)
    configure_file ("${SBL_DIR}/share/cmake/Modules/SBLConfig.h.in" "${PROJECT_BINARY_DIR}/SBLConfig.h")
  endif()
endif()

include_directories("${PROJECT_BINARY_DIR}")

include(${SBL_CMAKE_DIR}/SBL_UseLibraries.cmake)
include(${SBL_CMAKE_DIR}/SBL_UseCore.cmake)
include(${SBL_CMAKE_DIR}/SBL_UseModels.cmake)
include(${SBL_CMAKE_DIR}/SBL_CreateSBLProgram.cmake)

if("${CMAKE_BUILD_TYPE}" STREQUAL "Debug")
#Traits class defines types that are not used locally, so we desactive these warnings
#In the CGAL mesher, there are unused variables ?
#add_definitions(-Wall -Wno-unused-local-typedefs -Wno-unused-variable)
add_definitions(-Wall -Wno-unused-local-typedefs)
endif()

if(BUILD_STATIC_SBL)
  message(STATUS "Building STATIC executables...")
  set(CMAKE_EXE_LINKER_FLAGS "-static")
  set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} pthread)
endif()

if(SBL_OPENMP)
  message(STATUS "Using OpenMP...")
  find_package(OpenMP)
  if(OPENMP_FOUND)
    set(CMAKE_EXE_LINKER_FLAGS " ${CMAKE_EXE_LINKER_FLAGS} ${OpenMP_CXX_FLAGS}")
    add_definitions(-DSBL_OPENMP)
  else()
    message(STATUS "OpenMP not found !")
  endif()
endif()

if(SBL_PROFILING)
  set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -pg")  
  add_definitions(-pg -g)
endif()
