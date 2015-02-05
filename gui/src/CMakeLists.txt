project(SBLApplicationMaker)

cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS Qt4 Boost)
find_package(SBL)

if(SBL_FOUND)


  include(${SBL_USE_FILE}) 
  include_directories(${CMAKE_SOURCE_DIR})
  create_sbl_visual_program(sbl-application-maker) 

endif()
