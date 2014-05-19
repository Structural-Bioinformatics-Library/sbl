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

  add_executable(sbl-intervor-loaded-labels-atomic.exe sbl-intervor-loaded-labels-atomic.cpp)
  add_executable(sbl-intervor-ABW-atomic.exe sbl-intervor-ABW-atomic.cpp)
  add_executable(sbl-intervor-ABW-coarse-grain-one-per-residue.exe sbl-intervor-ABW-coarse-grain-one-per-residue.cpp)
  add_executable(sbl-intervor-ABW-coarse-grain-two-per-residue.exe sbl-intervor-ABW-coarse-grain-two-per-residue.cpp)
  add_executable(sbl-intervor-IGAgW-atomic.exe sbl-intervor-IGAgW-atomic.cpp)
<<<<<<< HEAD
  add_executable(sbl-intervor-IGAgW-fine-grained-atomic.exe sbl-intervor-IGAgW-fine-grained-atomic.cpp)
=======
  add_executable(intervor-IGAgW-fine-grained-atomic.exe intervor-IGAgW-fine-grained-atomic.cpp)
>>>>>>> a29faa594e6dac27b5bdeab6629e6a76e1c2d6e4
  add_executable(sbl-intervor-IGAgW-coarse-grain-one-per-residue.exe sbl-intervor-IGAgW-coarse-grain-one-per-residue.cpp)
  add_executable(sbl-intervor-IGAgW-coarse-grain-two-per-residue.exe sbl-intervor-IGAgW-coarse-grain-two-per-residue.cpp)

  target_link_libraries(sbl-intervor-loaded-labels-atomic.exe ${SBL_COMMON_LIBS})
  target_link_libraries(sbl-intervor-ABW-atomic.exe ${SBL_COMMON_LIBS})
  target_link_libraries(sbl-intervor-ABW-coarse-grain-one-per-residue.exe ${SBL_COMMON_LIBS})
  target_link_libraries(sbl-intervor-ABW-coarse-grain-two-per-residue.exe ${SBL_COMMON_LIBS})
  target_link_libraries(sbl-intervor-IGAgW-atomic.exe ${SBL_COMMON_LIBS})
<<<<<<< HEAD
  target_link_libraries(sbl-intervor-IGAgW-fine-grained-atomic.exe boost_program_options boost_serialization pthread)
  target_link_libraries(sbl-intervor-IGAgW-fine-grained-atomic.exe ${SBL_COMMON_LIBS})
  target_link_libraries(sbl-intervor-IGAgW-atomic.exe boost_program_options boost_serialization pthread)
=======
  target_link_libraries(intervor-IGAgW-fine-grained-atomic.exe ${SBL_COMMON_LIBS})
>>>>>>> a29faa594e6dac27b5bdeab6629e6a76e1c2d6e4
  target_link_libraries(sbl-intervor-IGAgW-coarse-grain-one-per-residue.exe ${SBL_COMMON_LIBS})
  target_link_libraries(sbl-intervor-IGAgW-coarse-grain-two-per-residue.exe ${SBL_COMMON_LIBS})

  install(TARGETS sbl-intervor-loaded-labels-atomic.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS sbl-intervor-ABW-atomic.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS sbl-intervor-ABW-coarse-grain-one-per-residue.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS sbl-intervor-ABW-coarse-grain-two-per-residue.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS sbl-intervor-IGAgW-atomic.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
<<<<<<< HEAD
  install(TARGETS sbl-intervor-IGAgW-fine-grained-atomic.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
=======
  install(TARGETS intervor-IGAgW-fine-grained-atomic.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
>>>>>>> a29faa594e6dac27b5bdeab6629e6a76e1c2d6e4
  install(TARGETS sbl-intervor-IGAgW-coarse-grain-one-per-residue.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS sbl-intervor-IGAgW-coarse-grain-two-per-residue.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")

else()

  message(STATUS "This program requires the CGAL and SBL libraries, and will not be compiled.")

endif()
