cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

include(${CMAKE_ROOT}/Modules/FindPkgConfig.cmake)
pkg_search_module(EIGEN eigen2 eigen3)

find_package(SBL)
find_package(CGAL)

if (SBL_FOUND AND CGAL_FOUND AND EIGEN_FOUND)

  include( ${CGAL_USE_FILE} )
  include( ${SBL_USE_FILE} )

  include_directories(${EIGEN_INCLUDE_DIRS})
  
  add_executable(example_nearest_neighbors_graph_builder.exe example_nearest_neighbors_graph_builder.cpp)
  add_executable(example_nearest_neighbors_graph_builder_with_edge_weight.exe example_nearest_neighbors_graph_builder_with_edge_weight.cpp)
  add_executable(compute_mst_from_nng.exe compute_mst_from_nng.cpp)

  target_link_libraries(compute_mst_from_nng.exe ${SBL_COMMON_LIBS})

else()

  message(STATUS "This program requires the ABS Software Suite libraries, and will not be compiled.")

endif()

