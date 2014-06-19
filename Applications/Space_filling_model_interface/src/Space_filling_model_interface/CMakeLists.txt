project(Space_filling_model_interface)

cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(CGAL)
find_package(SBL)
if ( CGAL_FOUND AND SBL_FOUND )

  include(${CGAL_USE_FILE}) 
  include(${SBL_USE_FILE}) 

  add_executable(sbl-intervor-ABW-atomic.exe sbl-intervor-ABW-atomic.cpp)

  target_link_libraries(sbl-intervor-ABW-atomic.exe ${SBL_COMMON_LIBS})
  install(TARGETS sbl-intervor-ABW-atomic.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")

else()

  message(STATUS "This program requires the CGAL and SBL libraries, and will not be compiled.")

endif()
