project( application_skeleton )

CMAKE_MINIMUM_REQUIRED(VERSION 2.6)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

include(${CMAKE_ROOT}/Modules/FindPkgConfig.cmake)
pkg_search_module(EIGEN eigen2 eigen3)
 
find_package(CGAL)
find_package(ABSSS)

if ( CGAL_FOUND AND ABSSS_FOUND)

  include( ${CGAL_USE_FILE} )
  include( ${ABSSS_USE_FILE} )

  include_directories(${EIGEN_INCLUDE_DIRS})

  if(WITH_STATIC_APPLICATIONS)
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -static")
  endif()


  add_executable(modeclust-lrmsd.exe modeclust-lrmsd.cpp) 
  add_executable(modeclust-euclid.exe modeclust-euclid.cpp) 

if(WITH_STATIC_APPLICATIONS)
 set(LIBS boost_program_options boost_serialization pthread)
else()
 set(LIBS boost_program_options boost_serialization)
endif()

target_link_libraries(modeclust-lrmsd.exe ${LIBS}) 
target_link_libraries(modeclust-euclid.exe ${LIBS}) 
  
else()
  message(STATUS "This program requires the EIGEN and CGAL libraries, and the ABS Software Suite, and will not be compiled.")
endif()

