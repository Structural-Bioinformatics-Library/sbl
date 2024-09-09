project (HMC)

cmake_minimum_required(VERSION 3.12)

# NOTE: This is not consistent. Should use the macro sbl_create_something ///
# and also call the SBL_UseBoost etc

if(DEFINED ENV{IRRAM_DIR})
  message(STATUS "iRRAM found")
  if(EXISTS ${IRRAM_DIR}/lib)

#    set(SBL_USE_LIBS CGAL)
    find_package(CGAL)
    find_package(Boost COMPONENTS program_options REQUIRED)

    include_directories($ENV{IRRAM_DIR}/include)
    message(STATUS "include for iRRAM is $ENV{IRRAM_DIR}/include")
    include_directories(${Boost_INCLUDE_DIR} ${CGAL_INCLUDE_DIRS})

    link_directories($ENV{IRRAM_DIR}/lib)
    add_executable(sbl-HMC-polytope-sampler.exe sbl-HMC-polytope-sampler.cpp)

    set_target_properties(sbl-HMC-polytope-sampler.exe PROPERTIES CXX_STANDARD 14)
    set_target_properties(sbl-HMC-polytope-sampler.exe PROPERTIES CXX_STANDARD_REQUIRED ON)

    target_link_libraries(sbl-HMC-polytope-sampler.exe ${Boost_LIBRARIES} Boost::program_options iRRAM mpfr gmp)
    
 else()
   MESSAGE(STATUS "iRRAM installed but /lib and/or /include not found. please check")
 endif()

else()
  message(STATUS "iRRAM not found: install and define the environment variable IRRAM_DIR")
endif()

