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

  add_executable(sbl-alpha-complex-pdb.exe sbl-alpha-complex-pdb.cpp)
  #add_executable(sbl-alpha-complex-txt.exe sbl-alpha-complex-txt.cpp)

  target_link_libraries(sbl-alpha-complex-pdb.exe  ${SBL_COMMON_LIBS})
  #target_link_libraries(sbl-alpha-complex-txt.exe  ${SBL_COMMON_LIBS})

else()

  message(STATUS "This program requires the CGAL and the ESBTL libraries, and the ABS Software Suite, and will not be compiled.")

endif()
