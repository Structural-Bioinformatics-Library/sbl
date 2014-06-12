cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(SBL)
find_package(CGAL)

if ( CGAL_FOUND AND SBL_FOUND )

  include(${SBL_USE_FILE}) 
  include(${CGAL_USE_FILE}) 

  add_executable(example_alpha_complex_module_bis.exe
		 example_alpha_complex_module_bis.cpp)

  target_link_libraries(example_alpha_complex_module_bis.exe ${SBL_COMMON_LIBS})

else()

  message(STATUS "This program requires the CGAL and SBL libraries, and will not be compiled.")

endif()
