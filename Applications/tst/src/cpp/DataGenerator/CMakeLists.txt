project(datagenerator)

CMAKE_MINIMUM_REQUIRED(VERSION 2.6)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)
set (CMAKE_BUILD_TYPE Release) 

 
# advanced; for backward compatibility
#if ( COMMAND cmake_policy )
#  cmake_policy( SET CMP0003 NEW )  
#endif()
 

#set(CMAKE_EXE_LINKER_FLAGS ${CMAKE_EXE_LINKER_FLAGS} -static)
 

SET(ENV{CGAL_DIR} "$ENV{CGAL_DIR_BASE}${CMAKE_BUILD_TYPE}" )

message(CGAL_DIR: $ENV{CGAL_DIR})

find_package(CGAL)

if ( CGAL_FOUND )
   # Select flags.
   #SET(CMAKE_CXX_FLAGS "-Wall -fno-rtti")
#SET(CMAKE_CXX_FLAGS "-Wall")
   #SET(CMAKE_CXX_FLAGS_RELWITHDEBINFO "-O2 -g")
   #SET(CMAKE_CXX_FLAGS_RELEASE "-O2")
   # std option
   #SET(CMAKE_CXX_FLAGS_DEBUG  "-O0 -g")

  # include_directories( $ENV{ESBTL_INCLUDE} )

  include( ${CGAL_USE_FILE} )
  # uncomment the following line to profile
  # SET(CMAKE_CXX_FLAGS_DEBUG "-pg -g" CACHE STRING "Debug options." FORCE)
    
  ## list of .C or .cpp files, to be passes to add_library  
  set(CFILES  Application_manager_datagenerator.cpp ) #Debug.cpp
  ## set(CFILES ${CFILES} more_cfiles)
  add_library (Base STATIC ${CFILES})

  ## files containing a main 
  add_executable(datagenerator.exe main.cpp)

  set(LIBS boost_program_options boost_regex boost_serialization)

#  target_link_libraries(Base /usr/local/gmp-mpfr/lib/libgmp.a)
  target_link_libraries(datagenerator.exe Base ${LIBS})
  
else()
    message(STATUS "This program requires the CGAL library, and will not be compiled.")
endif()


