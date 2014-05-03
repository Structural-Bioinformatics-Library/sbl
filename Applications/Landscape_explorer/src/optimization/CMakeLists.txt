cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

find_package(CGAL)
find_package(ABSSS)
## include dirs for Eigen
include_directories( $ENV{EIGEN} )
if ( CGAL_FOUND AND ABSSS_FOUND)

  include( ${CGAL_USE_FILE} )
  include( ${ABSSS_USE_FILE} )

 if(WITH_PROFILING)
  set(CMAKE_EXE_LINKER_FLAGS "-pg")  
  add_definitions(-pg -g)
endif()
  add_definitions(-Df2cFortran)
  add_definitions(-DBLN_DIMENSION=207)
  enable_language(Fortran)
  add_library (BLN STATIC ../BLN_cfortran/intcoords.f90 ../BLN_cfortran/BLN0.f90 ../BLN_cfortran/dprand.f) 


  include_directories(/auto/sop-nas2a/u/sop-nas2a/vol/home_abs/croth/projects/proj-soft/abs-soft-suite/ABS-applications/TRRT_sampler/src/BLN_cfortran)
  link_directories(/auto/sop-nas2a/u/sop-nas2a/vol/home_abs/croth/projects/proj-soft/abs-soft-suite/ABS-applications/TRRT_sampler/src/BLN_cfortran)


  include_directories($ENV{IPOPT_ROOT}/include)
  link_directories($ENV{IPOPT_ROOT}/lib)
  link_directories(/usr/local/lib)


#  include_directories($ENV{ANN_DIR}/include)
#  link_directories($ENV{ANN_DIR}/lib)
  add_executable(test-atomistic-optimization.exe test-atomistic-optimization.cpp Atomistic_optimization.cpp)
  add_executable(test-spherical-optimization.exe test-spherical-optimization.cpp Spherical_optimizer.cpp)
  add_executable(test-unconstrained-optimization.exe test-unconstrained-optimization.cpp Unconstrained_optimizer.cpp)


  target_link_libraries(test-atomistic-optimization.exe  boost_serialization boost_program_options BLN ipopt dl coinhsl lapack blas m)
  target_link_libraries(test-spherical-optimization.exe  boost_serialization boost_program_options BLN ipopt dl coinhsl lapack blas m)
  target_link_libraries(test-unconstrained-optimization.exe  boost_serialization boost_program_options BLN ipopt dl coinhsl lapack blas m)


else()

  message(STATUS "This program requires the CGAL, ABSSS libraries, and will not be compiled.")

endif()

