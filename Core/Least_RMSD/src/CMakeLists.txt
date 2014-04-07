cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

include(${CMAKE_ROOT}/Modules/FindPkgConfig.cmake)
pkg_search_module(EIGEN eigen2 eigen3)

find_package(ABSSS)
find_package(CGAL)

if(CGAL_FOUND AND ABSSS_FOUND AND EIGEN_FOUND)

  include(${ABSSS_USE_FILE})  
  include( ${CGAL_USE_FILE} )

  include_directories(${EIGEN_INCLUDE_DIRS})

  add_executable(sbl-lrmsd-conformations.exe sbl-lrmsd-conformations.cpp)
  add_executable(sbl-lrmsd-symmetric-difference.exe sbl-lrmsd-symmetric-difference.cpp)
  add_executable(sbl-lrmsd-pdb.exe sbl-lrmsd-pdb.cpp)

  if(WITH_STATIC_UTILITIES)
     set(LOCAL_LIBS boost_program_options pthread)
  else()
     set(LOCAL_LIBS boost_program_options)    
  endif()  

  target_link_libraries(sbl-lrmsd-conformations.exe ${LOCAL_LIBS})
  target_link_libraries(sbl-lrmsd-symmetric-difference.exe ${LOCAL_LIBS})
  target_link_libraries(sbl-lrmsd-pdb.exe ${LOCAL_LIBS})

  install(TARGETS sbl-lrmsd-conformations.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS sbl-lrmsd-symmetric-difference.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")
  install(TARGETS sbl-lrmsd-pdb.exe DESTINATION "${CMAKE_INSTALL_PREFIX}/bin")


else()

  message(STATUS "This program requires the EIGEN and CGAL libraries, and the ABS Software Suite, and will not be compiled.")

endif()
