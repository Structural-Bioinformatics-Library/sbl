project(Conformational_clustering)

CMAKE_MINIMUM_REQUIRED(VERSION 2.6)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

include(${CMAKE_ROOT}/Modules/FindPkgConfig.cmake)
pkg_search_module(EIGEN eigen2 eigen3)
 
find_package(CGAL)
find_package(SBL)

if ( CGAL_FOUND AND SBL_FOUND)

  include( ${CGAL_USE_FILE} )
  include( ${SBL_USE_FILE} )

  include_directories(${EIGEN_INCLUDE_DIRS})

  if(BUILD_STATIC_SBL)
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -static")
    set(COMMON_LIBS boost_program_options boost_serialization pthread)
  else()
    set(COMMON_LIBS boost_program_options boost_serialization)
  endif()


  add_executable(modeclust-lrmsd.exe modeclust-lrmsd.cpp) 
  add_executable(modeclust-euclid.exe modeclust-euclid.cpp) 
  add_executable(modeclust-internal-coordinates.exe modeclust-internal-coordinates.cpp) 

  target_link_libraries(modeclust-lrmsd.exe ${COMMON_LIBS}) 
  target_link_libraries(modeclust-euclid.exe ${COMMON_LIBS}) 
  target_link_libraries(modeclust-internal-coordinates.exe ${COMMON_LIBS}) 

  install(TARGETS modeclust-lrmsd.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS modeclust-euclid.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS modeclust-internal-coordinates.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  
else()
  message(STATUS "This program requires the EIGEN, CGAL and SBL libraries, and will not be compiled.")
endif()

