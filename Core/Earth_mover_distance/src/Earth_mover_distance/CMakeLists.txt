project( Earth_mover_distance )

CMAKE_MINIMUM_REQUIRED(VERSION 2.6)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)
#set (CMAKE_BUILD_TYPE Release) 

set(SBL_USE_LIBS CGAL Boost)
find_package(SBL)

if ( SBL_FOUND )
  include(${SBL_USE_FILE})

  create_sbl_program(sbl-transition-graph-from-voronoi-diagram)  
  create_sbl_program(sbl-emd-euclid)
  create_sbl_program(sbl-emd-lrmsd)
  
else()
  
    message(STATUS "This program requires the CGAL and Boost libraries, and will not be compiled.")
  
endif()
