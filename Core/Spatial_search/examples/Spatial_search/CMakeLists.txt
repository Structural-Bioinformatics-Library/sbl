cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(ABSSS)
find_package(CGAL)
if (ABSSS_FOUND AND CGAL_FOUND)

  include(${ABSSS_USE_FILE}) 
  include(${CGAL_USE_FILE})   
  include_directories($ENV{FLANN_ROOT}/include)

  add_executable(example_ANN_metric_space_LAESA.exe example_ANN_metric_space_LAESA.cpp)
  add_executable(example_ANN_metric_space_proximity_forest.exe example_ANN_metric_space_proximity_forest.cpp)
  add_executable(example_compare_naive_to_proximity_forest.exe example_compare_naive_to_proximity_forest.cpp)

else()

  message(STATUS "This program requires the CGAL library and the ABS Software Suite, and will not be compiled.")

endif()
