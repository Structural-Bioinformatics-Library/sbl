project(Space_filling_model_shelling_diagram_surface_encoding)

cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(CGAL QUIET COMPONENTS Core)
find_package(SBL)

if ( CGAL_FOUND AND SBL_FOUND )

  include(${CGAL_USE_FILE}) 
  include(${SBL_USE_FILE}) 

  add_executable(sbl-vorshell-bp-ABW-atomic.exe sbl-vorshell-bp-ABW-atomic.cpp)
  add_executable(sbl-vorshell-bp-ABW-atomic_by_label.exe sbl-vorshell-bp-ABW-atomic_by_label.cpp)

  target_link_libraries(sbl-vorshell-bp-ABW-atomic.exe ${SBL_COMMON_LIBS})
  target_link_libraries(sbl-vorshell-bp-ABW-atomic_by_label.exe ${SBL_COMMON_LIBS})

  install(TARGETS sbl-vorshell-bp-ABW-atomic.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS sbl-vorshell-bp-ABW-atomic_by_label.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")

else()

  message(STATUS "This program requires the CGAL and SBL libraries, and will not be compiled.")

endif()
