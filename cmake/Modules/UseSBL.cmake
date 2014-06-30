#This modules tries to find SBL
# Once done this will define
#
#  SBL_FOUND - Set to true when SBL is found.
#  SBL_USE_FILE - CMake file to use SBL.
# 

include_directories(${CMAKE_SOURCE_DIR})
include(${SBL_CMAKE_DIR}/SBL_UseLibraries.cmake)
include(${SBL_CMAKE_DIR}/SBL_UseCore.cmake)
include(${SBL_CMAKE_DIR}/SBL_UseModels.cmake)
include(${SBL_CMAKE_DIR}/SBL_CreateSingleSourceSBLProgram.cmake)
