project( Earth_mover_distance )

CMAKE_MINIMUM_REQUIRED(VERSION 2.6)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)
#set (CMAKE_BUILD_TYPE Debug) 
#set (CMAKE_BUILD_TYPE Release) 

set(SBL_USE_LIBS CGAL)
find_package(SBL)

if ( SBL_FOUND )
  include(${SBL_USE_FILE})

  set(CFILES EMD_CC_manager.cpp)
  add_library (Base STATIC ${CFILES})
  
  set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} Base boost_program_options boost_regex boost_serialization boost_timer boost_filesystem)

  create_sbl_program(sbl-transition-graph-from-voronoi-diagram)  
  create_sbl_program(sbl-emd-cc)
  create_sbl_program(sbl-emd)
  
else()
  
    message(STATUS "This program requires the CGAL library, and will not be compiled.")
  
endif()
