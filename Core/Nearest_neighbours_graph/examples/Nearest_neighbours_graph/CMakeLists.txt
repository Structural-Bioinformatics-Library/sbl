cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(CGAL)
find_package(ABSSS)
find_package(ABSSSA)

if ( CGAL_FOUND AND ABSSS_FOUND AND ABSSSA_FOUND)

  include( ${CGAL_USE_FILE} )
  include( ${ABSSS_USE_FILE} )
  include( ${ABSSSA_USE_FILE} )
  
## include directories for ANN
  include_directories( $ENV{ANN_DIR}/include )
  link_directories(  $ENV{ANN_DIR}/lib )

  add_executable(example_nng_ann.exe example_nng_ann.cpp)
  target_link_libraries(example_nng_ann.exe ANN)


  add_executable(example_nng_laesa.exe example_nng_laesa.cpp)

  add_executable(example_nng_grid.exe example_nng_grid.cpp)
  
   add_executable(example_nng_exact_naive.exe example_nng_exact_naive.cpp)

else()

  message(STATUS "This program requires the CGAL, ABSSS, ABSSSA libraries, and will not be compiled.")

endif()

