cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(CGAL)
find_package(SBL)
## include dirs for Eigen
include_directories( $ENV{EIGEN} )
if ( CGAL_FOUND AND SBL_FOUND)

  include( ${CGAL_USE_FILE} )
  include( ${SBL_USE_FILE} )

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

 # include_directories($ENV{FLANN_ROOT}/include)

  include_directories(/auto/sop-nas2a/u/sop-nas2a/vol/home_abs/croth/projects/proj-soft/sbl/Applications/TRRT_sampler/src/BLN_cfortran)
#  link_directories(/auto/sop-nas2a/u/sop-nas2a/vol/home_abs/croth/projects/proj-soft/sbl/Applications/TRRT_sampler/src/BLN_cfortran)
#IPOPT
  include_directories($ENV{IPOPT_ROOT}/include)
  link_directories($ENV{IPOPT_ROOT}/lib)
  link_directories(/usr/local/lib)
#  include_directories($ENV{ANN_DIR}/include)
#  link_directories($ENV{ANN_DIR}/lib)

if(WITH_STATIC_APPLICATIONS)
set(LOCALLIBS boost_serialization boost_system boost_filesystem boost_program_options BLN ipopt dl coinhsl lapack blas m pthread)
else()
set(LOCALLIBS boost_serialization boost_system boost_filesystem boost_program_options BLN ipopt dl coinhsl lapack blas m)
endif()

#  add_executable(test test.cpp)
 # target_link_libraries(test pthread)

  add_executable(trrt-sampler-2D.exe trrt-sampler-2D.cpp)
  add_executable(trrt-sampler-BLN.exe trrt-sampler-BLN.cpp optimization/Spherical_optimizer.cpp optimization/Unconstrained_optimizer.cpp)
  add_executable(assesment-trrt-random-BLN.exe assesment-trrt-random-BLN.cpp)
  add_executable(generate-random-quenched-BLN.exe generate-random-quenched-BLN.cpp optimization/Spherical_optimizer.cpp optimization/Unconstrained_optimizer.cpp)
  target_link_libraries(trrt-sampler-2D.exe ${LOCALLIBS})

  target_link_libraries(trrt-sampler-BLN.exe ${LOCALLIBS})
  target_link_libraries(generate-random-quenched-BLN.exe ${LOCALLIBS})
  target_link_libraries(assesment-trrt-random-BLN.exe ${LOCALLIBS})

  add_executable(trrt-sampler-BLN-rtree.exe trrt-sampler-BLN-rtree.cpp)
  add_executable(trrt-sampler-2D-rtree.exe trrt-sampler-2D-rtree.cpp)
  target_link_libraries(trrt-sampler-2D-rtree.exe ${LOCALLIBS})
  target_link_libraries(trrt-sampler-BLN-rtree.exe ${LOCALLIBS})

else()

  message(STATUS "This program requires the CGAL and SBL libraries, and will not be compiled.")

endif()

