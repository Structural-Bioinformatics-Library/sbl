project( Kmeans)

CMAKE_MINIMUM_REQUIRED(VERSION 2.6)

set(CMAKE_BUILD_TYPE Debug)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

SET( CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -g" ) 

set(SBL_USE_LIBS ESBTL CGAL Boost)
find_package(SBL)

if ( SBL_FOUND )
  include(${SBL_USE_FILE})
  
  create_sbl_program(example-kmeans)

endif()
