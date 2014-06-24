project(Conformational_clustering)

CMAKE_MINIMUM_REQUIRED(VERSION 2.6)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

set(SBL_WITH_EIGEN ON)
set(SBL_WITH_CGAL  ON)

find_package(SBL)

if (SBL_FOUND)

  include( ${SBL_USE_FILE} )

#  add_executable(sbl-modeclust-lrmsd.exe sbl-modeclust-lrmsd.cpp) 
  add_executable(sbl-modeclust-euclid.exe sbl-modeclust-euclid.cpp) 
#  add_executable(sbl-modeclust-internal-coordinates.exe sbl-modeclust-internal-coordinates.cpp) 

 # target_link_libraries(sbl-modeclust-lrmsd.exe ${SBL_COMMON_LIBS}) 
  target_link_libraries(sbl-modeclust-euclid.exe ${SBL_COMMON_LIBS}) 
 # target_link_libraries(sbl-modeclust-internal-coordinates.exe ${SBL_COMMON_LIBS}) 

 # install(TARGETS sbl-modeclust-lrmsd.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS sbl-modeclust-euclid.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
 # install(TARGETS sbl-modeclust-internal-coordinates.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  
else()
  message(STATUS "This program requires the EIGEN, CGAL and SBL libraries, and will not be compiled.")
endif()

