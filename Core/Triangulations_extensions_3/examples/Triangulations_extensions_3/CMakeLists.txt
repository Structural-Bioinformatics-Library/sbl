cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(ABSSS)
find_package(CGAL)

if ( CGAL_FOUND AND ABSSS_FOUND)

  include(${ABSSS_USE_FILE})  
  include( ${CGAL_USE_FILE} )

  add_executable(example_triangulation_extension_3.exe
		 example_triangulation_extension_3.cpp)
  add_executable(example_delaunay_triangulation_extension_3.exe 
		 example_delaunay_triangulation_extension_3.cpp)
  add_executable(example_regular_triangulation_extension_3.exe 
  		 example_regular_triangulation_extension_3.cpp)

  target_link_libraries(example_triangulation_extension_3.exe boost_serialization)
  target_link_libraries(example_delaunay_triangulation_extension_3.exe boost_serialization)
  target_link_libraries(example_regular_triangulation_extension_3.exe boost_serialization)

else()

  message(STATUS "This program requires the CGAL library and the ABS Software Suite, and will not be compiled.")

endif()
