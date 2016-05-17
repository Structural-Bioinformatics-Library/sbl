project( Apurva )

CMAKE_MINIMUM_REQUIRED(VERSION 2.6)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

set(SBL_USE_LIBS ESBTL CGAL Boost)
find_package(SBL)

if ( SBL_FOUND )
  include(${SBL_USE_FILE})
  
  create_sbl_program(example-apurva)
  
else()

  message(STATUS "This program requires the CGAL and Boost libraries and will not be compiled.")

endif()
