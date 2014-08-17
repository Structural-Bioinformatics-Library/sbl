#This modules tries to find SBL
# Once done this will define
#
#  SBL_FOUND - Set to true when SBL is found.
#  SBL_USE_FILE - CMake file to use SBL.
# 

set(SBL_CMAKE_BUILD_TYPE ${CMAKE_BUILD_TYPE})

if(BUILD_STATIC_SBL)
  set(CMAKE_EXE_LINKER_FLAGS "-static-libgcc -static-libstdc++")
  message(STATUS "Building static executables: ${CMAKE_EXE_LINKER_FLAGS}")
  set(SBL_COMMON_LIBS pthread)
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
