cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

include(${CMAKE_ROOT}/Modules/FindPkgConfig.cmake)
pkg_search_module(EIGEN eigen3)

find_package(CGAL)
find_package(SBL)

if(CGAL_FOUND AND SBL_FOUND AND EIGEN_FOUND)
  
  include( ${CGAL_USE_FILE} )
  include(${SBL_USE_FILE})

  include_directories(${EIGEN_INCLUDE_DIRS})

  add_executable(sbl-lrmsd-conformations.exe sbl-lrmsd-conformations.cpp)
  add_executable(sbl-lrmsd-symmetric-difference.exe sbl-lrmsd-symmetric-difference.cpp) 
  add_executable(sbl-lrmsd-pdb.exe sbl-lrmsd-pdb.cpp) 
  add_executable(sbl-lrmsd-all-distances.exe sbl-lrmsd-all-distances.cpp)

  target_link_libraries(sbl-lrmsd-conformations.exe ${SBL_COMMON_LIBS})
  target_link_libraries(sbl-lrmsd-symmetric-difference.exe ${SBL_COMMON_LIBS}) 
  target_link_libraries(sbl-lrmsd-pdb.exe ${SBL_COMMON_LIBS}) 
  target_link_libraries(sbl-lrmsd-all-distances.exe ${SBL_COMMON_LIBS})

  install(TARGETS sbl-lrmsd-conformations.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS sbl-lrmsd-symmetric-difference.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS sbl-lrmsd-pdb.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")


else()

  message(STATUS "This program requires the EIGEN, CGAL and SBL libraries, and will not be compiled.")

endif()
