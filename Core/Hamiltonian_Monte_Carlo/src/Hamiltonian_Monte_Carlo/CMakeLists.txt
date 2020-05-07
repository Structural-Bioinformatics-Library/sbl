cmake_minimum_required (VERSION 2.6)
project (HMC)
set(CMAKE_CXX_STANDARD 17)

FIND_PACKAGE(Boost COMPONENTS program_options REQUIRED )
find_package(CGAL COMPONENTS Core)

if(DEFINED ENV{IRRAM_DIR})
  message(STATUS "iRRAM found")
  if(EXISTS ${IRRAM_DIR}/lib)

   include_directories($ENV{IRRAM_DIR}/include)
   message(STATUS "include for iRRAM is $ENV{IRRAM_DIR}/include")
   include_directories(${Boost_INCLUDE_DIR} ${CGAL_INCLUDE_DIRS})

   link_directories($ENV{IRRAM_DIR}/lib)
   add_executable(sbl-HMC-polytope-sampler.exe sbl-HMC-polytope-sampler.cpp)
   
   target_link_libraries(sbl-HMC-polytope-sampler.exe iRRAM mpfr gmp  CGAL CGAL_Core ${Boost_LIBRARIES} )
 else()
   MESSAGE(STATUS "iRRAM installed but /lib and/or /include not found. please check")
 endif()

else()
  message(STATUS "iRRAM not found: install and define the environment variable IRRAM_DIR")
endif()

