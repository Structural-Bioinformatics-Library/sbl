project(Space_filling_model_surface_volume)

cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(SBL)
find_package(CGAL)

if ( CGAL_FOUND AND SBL_FOUND )

  include(${SBL_USE_FILE}) 
  include(${CGAL_USE_FILE}) 

if(BUILD_STATIC_SBL)
  set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -static")
  set(COMMON_LIBS boost_program_options boost_serialization pthread)
else()
  set(COMMON_LIBS boost_program_options boost_serialization)
endif()

  add_executable(vorlume-txt-fastest.exe vorlume-txt-fastest.cpp)
  add_executable(vorlume-txt-sk-exact.exe vorlume-txt-sk-exact.cpp)
  add_executable(vorlume-txt-amap-exact.exe vorlume-txt-amap-exact.cpp)
  add_executable(vorlume-pdb-fastest.exe vorlume-pdb-fastest.cpp)
  add_executable(vorlume-pdb-sk-exact.exe vorlume-pdb-sk-exact.cpp)
  add_executable(vorlume-pdb-amap-exact.exe vorlume-pdb-amap-exact.cpp)

  target_link_libraries(vorlume-txt-fastest.exe ${COMMON_LIBS})
  target_link_libraries(vorlume-txt-sk-exact.exe ${COMMON_LIBS})
  target_link_libraries(vorlume-txt-amap-exact.exe ${COMMON_LIBS})
  target_link_libraries(vorlume-pdb-fastest.exe ${COMMON_LIBS})
  target_link_libraries(vorlume-pdb-sk-exact.exe ${COMMON_LIBS})
  target_link_libraries(vorlume-pdb-amap-exact.exe ${COMMON_LIBS})

  install(TARGETS vorlume-txt-fastest.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS vorlume-txt-sk-exact.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS vorlume-txt-amap-exact.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS vorlume-pdb-fastest.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS vorlume-pdb-sk-exact.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS vorlume-pdb-amap-exact.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")

else()

  message(STATUS "This program requires the CGAL and SBL libraries, and will not be compiled.")

endif()
