project(Space_filling_model_surface_volume)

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

  add_executable(sbl-vorlume-txt.exe sbl-vorlume-txt.cpp)
  add_executable(sbl-vorlume-pdb.exe sbl-vorlume-pdb.cpp)

  target_link_libraries(sbl-vorlume-txt.exe ${SBL_COMMON_LIBS})
  target_link_libraries(sbl-vorlume-pdb.exe ${SBL_COMMON_LIBS})

  install(TARGETS sbl-vorlume-txt.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS sbl-vorlume-pdb.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")

else()

  message(STATUS "This program requires the CGAL and SBL libraries, and will not be compiled.")

endif()
