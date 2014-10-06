cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(CGAL)
find_package(SBL)

## include dirs for Eigen
include(${CMAKE_ROOT}/Modules/FindPkgConfig.cmake)
pkg_search_module(EIGEN eigen2 eigen3)
if ( CGAL_FOUND AND SBL_FOUND AND EIGEN_FOUND)

  if(ACCEPT_METROPOLIS_WITH_RANGE)
    add_definitions(-DACCEPT_METROPOLIS_WITH_RANGE)
  endif()
  if(WITH_QUENCH)
    add_definitions(-DWITH_QUENCH)
  endif()

  include( ${CGAL_USE_FILE} )
  include( ${SBL_USE_FILE} )

  include_directories(${EIGEN_INCLUDE_DIRS})
  include_directories(.)

 if(WITH_PROFILING)
  set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -pg")  
  add_definitions(-pg -g)
endif()
if(WITH_STATIC_APPLICATIONS)
  set(CMAKE_EXE_LINKER_FLAGS "-static")
  message("Building static applications: ${CMAKE_EXE_LINKER_FLAGS}")
endif()

  add_definitions(-Df2cFortran)
  add_definitions(-DBLN_DIMENSION=207)
  enable_language(Fortran)
  add_library (BLN STATIC BLN_cfortran/intcoords.f90 BLN_cfortran/BLN0.f90 BLN_cfortran/dprand.f) 
  add_library (Optimizer STATIC optimization/Spherical_optimizer.cpp optimization/Unconstrained_optimizer.cpp) 
  target_link_libraries(Optimizer BLN) 

 # include_directories($ENV{FLANN_ROOT}/include)

  include_directories(/auto/sop-nas2a/u/sop-nas2a/vol/home_abs/croth/projects/proj-soft/sbl/Applications/Landscape_explorer/src/BLN_cfortran)

#IPOPT
  include_directories($ENV{IPOPT_ROOT}/include)
  include_directories($ENV{COINHSL_DIR}/include)
  link_directories($ENV{IPOPT_ROOT}/lib)
  link_directories($ENV{COINHSL_DIR}/lib)
  link_directories(/usr/local/lib)

if(WITH_STATIC_APPLICATIONS)
set(LOCALLIBS boost_serialization boost_system boost_filesystem boost_program_options BLN Optimizer ipopt dl coinhsl lapack blas m pthread)
else()
set(LOCALLIBS boost_serialization boost_system boost_filesystem boost_program_options BLN Optimizer ipopt dl coinhsl lapack blas m)
endif()

#  add_executable(test test.cpp)
 # target_link_libraries(test pthread)

  add_executable(convert-bin2txt.exe convert-bin2txt.cpp)
  add_executable(trrt-BLN.exe trrt-BLN.cpp)
  add_executable(stratified-trrt-BLN.exe stratified-trrt-BLN.cpp)
  add_executable(bh-BLN.exe basin-hopping-BLN.cpp)
  add_executable(hybrid-trrt-bh-BLN.exe hybrid-TRRT-BH-BLN.cpp)
  add_executable(generate-energy-profiles.exe generate-energy-neighborhood-profiles.cpp)
  add_executable(generate-random-points.exe generate-random-points.cpp)
  add_executable(compare-acceptance-tests.exe compare-acceptance-tests.cpp)


#  add_executable(convert-cartesian-to-internal.exe convert-cartesian-to-internal.cpp)
 # add_executable(assesment-landscape-explorer-BLN.exe assesment-landscape-explorer-BLN.cpp)

  target_link_libraries(convert-bin2txt.exe boost_serialization)

  target_link_libraries(trrt-BLN.exe ${LOCALLIBS})
  target_link_libraries(stratified-trrt-BLN.exe ${LOCALLIBS})
  target_link_libraries(bh-BLN.exe ${LOCALLIBS})
  target_link_libraries(hybrid-trrt-bh-BLN.exe ${LOCALLIBS})
#  target_link_libraries(assesment-landscape-explorer-BLN.exe ${LOCALLIBS})
target_link_libraries(generate-energy-profiles.exe ${LOCALLIBS})
target_link_libraries(generate-random-points.exe ${LOCALLIBS})
target_link_libraries(compare-acceptance-tests.exe ${LOCALLIBS})

#  target_link_libraries(convert-cartesian-to-internal.exe ${LOCALLIBS})


else()

  message(STATUS "This program requires the CGAL and SBL libraries, and will not be compiled.")

endif()

