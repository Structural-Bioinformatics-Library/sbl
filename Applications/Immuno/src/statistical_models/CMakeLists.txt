project(src)
CMAKE_MINIMUM_REQUIRED(VERSION 2.6)

# set (CMAKE_BUILD_TYPE Debug)
set (CMAKE_BUILD_TYPE Release)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)
set(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS} -O3")
set (CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS} -pg")

find_package(SBL)
if (SBL_FOUND)

  include(${SBL_USE_FILE}) 

  set(SFILES Appli_manager.cpp)
  set(CFILES ../parsing/Parsing.cpp)

  add_library (SBase STATIC ${SFILES})
  add_library (CBase STATIC ${CFILES})

  add_executable(test.exe test.cpp)
  
  set(LIBS boost_program_options mpfr boost_serialization boost_timer boost_system boost_filesystem) 

  target_link_libraries(test.exe SBase CBase ${LIBS})

endif()