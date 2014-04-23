project(Space_filling_model_interface_finder)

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

  add_executable(sbl-bif-atomic.exe sbl-bif-atomic.cpp)
  add_executable(sbl-bif-loaded-labels-atomic.exe sbl-bif-loaded-labels-atomic.cpp)

  target_link_libraries(sbl-bif-atomic.exe ${SBL_COMMON_LIBS})
  target_link_libraries(sbl-bif-loaded-labels-atomic.exe ${SBL_COMMON_LIBS})

  install(TARGETS sbl-bif-atomic.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS sbl-bif-loaded-labels-atomic.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")

else()

  message(STATUS "This program requires the CGAL and SBL libraries, and will not be compiled.")

endif()
