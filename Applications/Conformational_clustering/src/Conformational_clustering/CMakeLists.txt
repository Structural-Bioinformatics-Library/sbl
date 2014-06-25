project(Conformational_clustering)

CMAKE_MINIMUM_REQUIRED(VERSION 2.6)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

#set(SBL_WITH_EIGEN ON)
#set(SBL_WITH_CGAL  ON)

set(SBL_USE_LIBS Eigen CGAL)
find_package(SBL)

if (SBL_FOUND)

  include( ${SBL_USE_FILE} )
  create_single_source_sbl_program(sbl-modeclust-euclid) 
  
else()
  message(STATUS "This program requires the SBL library, and will not be compiled.")
endif()

