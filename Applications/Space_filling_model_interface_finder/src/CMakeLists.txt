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

  add_executable(intervor-bif-atomic.exe intervor-bif-atomic.cpp)
  add_executable(intervor-bif-chain-loaded-label-atomic.exe intervor-bif-chain-loaded-label-atomic.cpp)

if(WITH_STATIC_APPLICATIONS)
  target_link_libraries(intervor-bif-atomic.exe boost_program_options boost_serialization pthread)
  target_link_libraries(intervor-bif-chain-loaded-label-atomic.exe boost_program_options boost_serialization pthread)
else()
  target_link_libraries(intervor-bif-atomic.exe boost_program_options boost_serialization)
  target_link_libraries(intervor-bif-chain-loaded-label-atomic.exe boost_program_options boost_serialization)
endif()

install(TARGETS intervor-bif-atomic.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
install(TARGETS intervor-bif-chain-loaded-label-atomic.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")

else()

  message(STATUS "This program requires the CGAL and the ABS Software Suite, and will not be compiled.")

endif()
