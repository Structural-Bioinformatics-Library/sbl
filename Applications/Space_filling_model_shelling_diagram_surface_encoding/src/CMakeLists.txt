project(Space_filling_model_shelling_diagram_surface_encoding)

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

  add_executable(vorshell-bp.exe vorshell-bp.cpp)

  target_link_libraries(vorshell-bp.exe ${COMMON_LIBS})

  install(TARGETS vorshell-bp.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")

else()

  message(STATUS "This program requires the CGAL and SBL libraries, and will not be compiled.")

endif()
