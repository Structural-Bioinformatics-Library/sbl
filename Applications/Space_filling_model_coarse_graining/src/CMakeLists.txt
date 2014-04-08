project(Space_filling_model_coarse_graining)

cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(SBL)
find_package(CGAL QUIET COMPONENTS Core)

if ( CGAL_FOUND AND SBL_FOUND )

  include(${SBL_USE_FILE}) 
  include(${CGAL_USE_FILE}) 

if(BUILD_STATIC_SBL)
  set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -static")
  set(COMMON_LIBS boost_program_options boost_serialization pthread)
else()
  set(COMMON_LIBS boost_program_options boost_serialization)
endif()

  add_executable(ballcovor-txt.exe ballcovor-txt.cpp)
  add_executable(ballcovor-pdb-U.exe ballcovor-pdb-U.cpp)
  add_executable(ballcovor-pdb-A.exe ballcovor-pdb-A.cpp)
  add_executable(ballcovor-pdb-C.exe ballcovor-pdb-C.cpp)

  target_link_libraries(ballcovor-txt.exe ${COMMON_LIBS})
  target_link_libraries(ballcovor-pdb-U.exe ${COMMON_LIBS})
  target_link_libraries(ballcovor-pdb-A.exe ${COMMON_LIBS})
  target_link_libraries(ballcovor-pdb-C.exe ${COMMON_LIBS})

  install(TARGETS ballcovor-txt.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS ballcovor-pdb-U.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS ballcovor-pdb-A.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS ballcovor-pdb-C.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")

else()

  message(STATUS "This program requires the CGAL and the SBL libraries, and will not be compiled.")

endif()
