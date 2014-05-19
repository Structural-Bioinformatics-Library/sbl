project(Space_filling_model_coarse_graining)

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

  add_executable(sbl-ballcovor-txt.exe sbl-ballcovor-txt.cpp)
  add_executable(sbl-ballcovor-pdb-U.exe sbl-ballcovor-pdb-U.cpp)
  add_executable(sbl-ballcovor-pdb-A.exe sbl-ballcovor-pdb-A.cpp)
  add_executable(sbl-ballcovor-pdb-C.exe sbl-ballcovor-pdb-C.cpp)

  target_link_libraries(sbl-ballcovor-txt.exe ${SBL_COMMON_LIBS})
  target_link_libraries(sbl-ballcovor-pdb-U.exe ${SBL_COMMON_LIBS})
  target_link_libraries(sbl-ballcovor-pdb-A.exe ${SBL_COMMON_LIBS})
  target_link_libraries(sbl-ballcovor-pdb-C.exe ${SBL_COMMON_LIBS})

  install(TARGETS sbl-ballcovor-txt.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS sbl-ballcovor-pdb-U.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS sbl-ballcovor-pdb-A.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS sbl-ballcovor-pdb-C.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")

else()

  message(STATUS "This program requires the CGAL and the SBL libraries, and will not be compiled.")

endif()
