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

if(WITH_STATIC_APPLICATIONS)
  set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -static")
endif()

  add_executable(intervor-loaded-labels-atomic.exe intervor-loaded-labels-atomic.cpp)
  add_executable(intervor-ABW-atomic.exe intervor-ABW-atomic.cpp)
  add_executable(intervor-ABW-coarse-grain-one-per-residue.exe intervor-ABW-coarse-grain-one-per-residue.cpp)
  add_executable(intervor-ABW-coarse-grain-two-per-residue.exe intervor-ABW-coarse-grain-two-per-residue.cpp)
  add_executable(intervor-IGAgW-atomic.exe intervor-IGAgW-atomic.cpp)
  add_executable(intervor-IGAgW-coarse-grain-one-per-residue.exe intervor-IGAgW-coarse-grain-one-per-residue.cpp)
  add_executable(intervor-IGAgW-coarse-grain-two-per-residue.exe intervor-IGAgW-coarse-grain-two-per-residue.cpp)

if(WITH_STATIC_APPLICATIONS)
  target_link_libraries(intervor-loaded-labels-atomic.exe boost_program_options boost_serialization pthread)
  target_link_libraries(intervor-ABW-atomic.exe boost_program_options boost_serialization pthread)
  target_link_libraries(intervor-ABW-coarse-grain-one-per-residue.exe boost_program_options boost_serialization pthread)
  target_link_libraries(intervor-ABW-coarse-grain-two-per-residue.exe boost_program_options boost_serialization pthread)
  target_link_libraries(intervor-IGAgW-atomic.exe boost_program_options boost_serialization pthread)
  target_link_libraries(intervor-IGAgW-coarse-grain-one-per-residue.exe boost_program_options boost_serialization pthread)
  target_link_libraries(intervor-IGAgW-coarse-grain-two-per-residue.exe boost_program_options boost_serialization pthread)
else()
  target_link_libraries(intervor-loaded-labels-atomic.exe boost_program_options boost_serialization)
  target_link_libraries(intervor-ABW-atomic.exe boost_program_options boost_serialization)
  target_link_libraries(intervor-ABW-coarse-grain-one-per-residue.exe boost_program_options boost_serialization)
  target_link_libraries(intervor-ABW-coarse-grain-two-per-residue.exe boost_program_options boost_serialization)
  target_link_libraries(intervor-IGAgW-atomic.exe boost_program_options boost_serialization)
  target_link_libraries(intervor-IGAgW-coarse-grain-one-per-residue.exe boost_program_options boost_serialization)
  target_link_libraries(intervor-IGAgW-coarse-grain-two-per-residue.exe boost_program_options boost_serialization)
endif()

install(TARGETS intervor-loaded-labels-atomic.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
install(TARGETS intervor-ABW-atomic.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
install(TARGETS intervor-ABW-coarse-grain-one-per-residue.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
install(TARGETS intervor-ABW-coarse-grain-two-per-residue.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
install(TARGETS intervor-IGAgW-atomic.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
install(TARGETS intervor-IGAgW-coarse-grain-one-per-residue.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
install(TARGETS intervor-IGAgW-coarse-grain-two-per-residue.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")

else()

  message(STATUS "This program requires the CGAL and the ESBTL libraries, and the ABS Software Suite, and will not be compiled.")

endif()
