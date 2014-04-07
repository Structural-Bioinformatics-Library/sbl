cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(ABSSS)
find_package(CGAL)

if ( CGAL_FOUND AND ABSSS_FOUND)

  include(${ABSSS_USE_FILE}) 
  include(${CGAL_USE_FILE}) 
  include_directories($ENV{ABS_SOFT_COMMON}/include_copy)  

  set(CMAKE_EXE_LINKER_FLAGS "-p -pg")
  set(CMAKE_CXX_FLAGS "-p -pg")  

  add_executable(example_union_of_balls_boundary_area_face_3.exe example_union_of_balls_boundary_area_face_3.cpp)
  target_link_libraries(example_union_of_balls_boundary_area_face_3.exe	crlibm -p -pg)
  add_executable(example_alpha_complex_3_edge_dual_restriction.exe example_alpha_complex_3_edge_dual_restriction.cpp)
  target_link_libraries(example_alpha_complex_3_edge_dual_restriction.exe crlibm -p -pg)
  add_executable(example_union_of_balls_volume_3.exe example_union_of_balls_volume_3.cpp)
  target_link_libraries(example_union_of_balls_volume_3.exe crlibm -p -pg)
else()

  message(STATUS "This program requires the CGAL library and the ABS Software Suite, and will not be compiled.")

endif()
