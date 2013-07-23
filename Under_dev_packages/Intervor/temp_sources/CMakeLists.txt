cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(CGAL)

if ( CGAL_FOUND )

  include( ${CGAL_USE_FILE} )

  include_directories ($ENV{ESBTL_INCLUDE} ./)

  include_directories (../../../ABS-core/include ./)
  include_directories (../../../ABS-models ./)

  add_executable(intervor.exe Application_manager.cpp intervor.cpp)

  target_link_libraries(intervor.exe boost_program_options boost_serialization)

  if(CMAKE_ABS_APPLICATIONS_BIN_DIR)
    install(TARGETS intervor.exe RUNTIME DESTINATION ${CMAKE_ABS_APPLICATIONS_BIN_DIR})
  endif()

else()
    message(STATUS "This program requires the CGAL library, and will not be compiled.")
endif()
