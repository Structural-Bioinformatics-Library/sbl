cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(ABSSS)
find_package(CGAL COMPONENTS Core)
set(CMAKE_EXE_LINKER_FLAGS "-pg -g")
if (CGAL_FOUND AND ABSSS_FOUND)

  include(${ABSSS_USE_FILE})  
  include(${CGAL_USE_FILE})  

  add_executable(example_knn_for_metric_space.exe example_knn_for_metric_space.cpp)
  add_executable(compare_nn_methods.exe compare_nn_methods.cpp)

else()

  message(STATUS "This program requires the ABS Software Suite, and will not be compiled.")

endif()
