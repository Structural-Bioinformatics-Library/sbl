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

  add_executable(sbl-vorlume-txt-fastest.exe sbl-vorlume-txt-fastest.cpp)
  add_executable(sbl-vorlume-txt-sk-exact.exe sbl-vorlume-txt-sk-exact.cpp)
  add_executable(sbl-vorlume-txt-amap-exact.exe sbl-vorlume-txt-amap-exact.cpp)
  add_executable(sbl-vorlume-pdb-fastest.exe sbl-vorlume-pdb-fastest.cpp)
  add_executable(sbl-vorlume-pdb-sk-exact.exe sbl-vorlume-pdb-sk-exact.cpp)
  add_executable(sbl-vorlume-pdb-amap-exact.exe sbl-vorlume-pdb-amap-exact.cpp)

  target_link_libraries(sbl-vorlume-txt-fastest.exe ${SBL_COMMON_LIBS})
  target_link_libraries(sbl-vorlume-txt-sk-exact.exe ${SBL_COMMON_LIBS})
  target_link_libraries(sbl-vorlume-txt-amap-exact.exe ${SBL_COMMON_LIBS})
  target_link_libraries(sbl-vorlume-pdb-fastest.exe ${SBL_COMMON_LIBS})
  target_link_libraries(sbl-vorlume-pdb-sk-exact.exe ${SBL_COMMON_LIBS})
  target_link_libraries(sbl-vorlume-pdb-amap-exact.exe ${SBL_COMMON_LIBS})

  install(TARGETS sbl-vorlume-txt-fastest.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS sbl-vorlume-txt-sk-exact.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS sbl-vorlume-txt-amap-exact.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS sbl-vorlume-pdb-fastest.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS sbl-vorlume-pdb-sk-exact.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS sbl-vorlume-pdb-amap-exact.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")

else()

  message(STATUS "This program requires the CGAL and SBL libraries, and will not be compiled.")

endif()
