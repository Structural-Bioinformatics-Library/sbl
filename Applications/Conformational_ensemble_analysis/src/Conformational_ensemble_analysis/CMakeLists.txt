cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

set(SBL_WITH_CGAL ON)
set(SBL_WITH_EIGEN ON)

find_package(SBL)

if (SBL_FOUND)

  include( ${SBL_USE_FILE} )
  
  sbl_single_source_program(analyse_conformational_ensemble)

else()

  message(STATUS "This program requires the SBL library, and will not be compiled.")

endif()

