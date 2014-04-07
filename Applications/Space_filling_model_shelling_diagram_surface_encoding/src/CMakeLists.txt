cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(ABSSS)
find_package(CGAL QUIET COMPONENTS Core)

if ( CGAL_FOUND AND ABSSS_FOUND )

  include(${ABSSS_USE_FILE}) 
  include(${CGAL_USE_FILE}) 

if(WITH_STATIC_APPLICATIONS)
  set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -static")
endif()

  add_executable(vorshell-bp.exe vorshell-bp.cpp)

if(WITH_STATIC_APPLICATIONS)
  target_link_libraries(vorshell-bp.exe boost_program_options boost_serialization pthread)
else()
  target_link_libraries(vorshell-bp.exe boost_program_options boost_serialization)
endif()

install(TARGETS vorshell-bp.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")

else()

  message(STATUS "This program requires the CGAL, and the ABS Software Suite, and will not be compiled.")

endif()
