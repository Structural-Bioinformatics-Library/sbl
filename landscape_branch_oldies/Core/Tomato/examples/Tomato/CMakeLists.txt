cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(CGAL)
find_package(ABSSSA)
find_package(ABSSS)
if ( CGAL_FOUND )

  include( ${CGAL_USE_FILE} )
  include( ${ABSSS_USE_FILE} )
  include( ${ABSSSA_USE_FILE} )
  include_directories( $ENV{ABS_SOFT_SUITE}/include )
  
## include directories for ANN
  include_directories( $ENV{ANN_DIR}/include )
  link_directories(  $ENV{ANN_DIR}/lib )
  include_directories( $ENV{EIGEN} )

  
 # add_executable(example_nng_ann.exe example_nng_ann.cpp)


   add_executable(tomato_BLN.exe tomato_BLN.cpp)

   add_executable(tomato_grid_dD.exe tomato_grid_dD.cpp)
  
 #  add_executable(example_nng_exact_naive.exe example_nng_exact_naive.cpp)

else()

  message(STATUS "This program requires the CGAL library, and will not be compiled.")

endif()

