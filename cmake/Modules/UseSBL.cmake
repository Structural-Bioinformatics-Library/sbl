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

configure_file ("${SBL_DIR}/cmake/Modules/SBLConfig.h.in" "${PROJECT_BINARY_DIR}/SBLConfig.h")
include_directories("${PROJECT_BINARY_DIR}")

set(SBL_CMAKE_BUILD_TYPE ${CMAKE_BUILD_TYPE})

if(BUILD_STATIC_SBL)
  message(STATUS "Building static executables...")
endif()

include(${SBL_CMAKE_DIR}/SBL_UseLibraries.cmake)
include(${SBL_CMAKE_DIR}/SBL_UseCore.cmake)
include(${SBL_CMAKE_DIR}/SBL_UseModels.cmake)
include(${SBL_CMAKE_DIR}/SBL_CreateSBLProgram.cmake)

if("${CMAKE_BUILD_TYPE}" STREQUAL "Debug")
#Traits class defines types that are not used locally, so we desactive these warnings
add_definitions(-Wall -Wno-unused-local-typedefs)
endif()

if(BUILD_STATIC_SBL AND "${CMAKE_BUILD_TYPE}" STREQUAL "Debug")
  message(STATUS "WARNING: you are trying to compile a static executable while cmake is set to Debug mode")
endif()

if(BUILD_STATIC_SBL)
  set(CMAKE_EXE_LINKER_FLAGS "-static")
  set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} pthread)
endif()