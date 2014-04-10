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

  add_executable(intervor-loaded-labels-atomic.exe intervor-loaded-labels-atomic.cpp)
  add_executable(intervor-ABW-atomic.exe intervor-ABW-atomic.cpp)
  add_executable(intervor-ABW-coarse-grain-one-per-residue.exe intervor-ABW-coarse-grain-one-per-residue.cpp)
  add_executable(intervor-ABW-coarse-grain-two-per-residue.exe intervor-ABW-coarse-grain-two-per-residue.cpp)
  add_executable(intervor-IGAgW-atomic.exe intervor-IGAgW-atomic.cpp)
  add_executable(intervor-IGAgW-coarse-grain-one-per-residue.exe intervor-IGAgW-coarse-grain-one-per-residue.cpp)
  add_executable(intervor-IGAgW-coarse-grain-two-per-residue.exe intervor-IGAgW-coarse-grain-two-per-residue.cpp)

  target_link_libraries(intervor-loaded-labels-atomic.exe ${SBL_COMMON_LIBS})
  target_link_libraries(intervor-ABW-atomic.exe ${SBL_COMMON_LIBS})
  target_link_libraries(intervor-ABW-coarse-grain-one-per-residue.exe ${SBL_COMMON_LIBS})
  target_link_libraries(intervor-ABW-coarse-grain-two-per-residue.exe ${SBL_COMMON_LIBS})
  target_link_libraries(intervor-IGAgW-atomic.exe ${SBL_COMMON_LIBS})
  target_link_libraries(intervor-IGAgW-coarse-grain-one-per-residue.exe ${SBL_COMMON_LIBS})
  target_link_libraries(intervor-IGAgW-coarse-grain-two-per-residue.exe ${SBL_COMMON_LIBS})

  install(TARGETS intervor-loaded-labels-atomic.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS intervor-ABW-atomic.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS intervor-ABW-coarse-grain-one-per-residue.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS intervor-ABW-coarse-grain-two-per-residue.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS intervor-IGAgW-atomic.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS intervor-IGAgW-coarse-grain-one-per-residue.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS intervor-IGAgW-coarse-grain-two-per-residue.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")

else()

  message(STATUS "This program requires the CGAL and SBL libraries, and will not be compiled.")

endif()
