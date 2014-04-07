cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(ABSSS)
find_package(CGAL)

if ( CGAL_FOUND AND ABSSS_FOUND )

  include(${ABSSS_USE_FILE}) 
  include(${CGAL_USE_FILE})  

  add_executable(test_triangulation_extension_3.exe 
  		 test_triangulation_extension_3.cpp) 
  add_executable(test_delaunay_triangulation_extension_3.exe  
  		 test_delaunay_triangulation_extension_3.cpp)
  add_executable(test_regular_triangulation_extension_3.exe
		 test_regular_triangulation_extension_3.cpp)

  target_link_libraries(test_triangulation_extension_3.exe boost_serialization)
  target_link_libraries(test_delaunay_triangulation_extension_3.exe boost_serialization)
  target_link_libraries(test_regular_triangulation_extension_3.exe boost_serialization)

  add_test(test_triangulation_extension_3 
           test_triangulation_extension_3.exe ${CMAKE_CURRENT_SOURCE_DIR}/data/points.txt)
  add_test(test_delaunay_triangulation_extension_3 
           test_delaunay_triangulation_extension_3.exe ${CMAKE_CURRENT_SOURCE_DIR}/data/points.txt)
  add_test(test_regular_triangulation_extension_3 
           test_regular_triangulation_extension_3.exe ${CMAKE_CURRENT_SOURCE_DIR}/data/spheres.txt)

include(CTest)

else()

  message(STATUS "This program requires the CGAL library and the ABS Software Suite, and will not be compiled.")

endif()
