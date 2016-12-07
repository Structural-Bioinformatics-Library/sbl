cmake_minimum_required(VERSION 2.6)

set(CMAKE_CXX_FLAGS "-std=c++11")
set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost LibXml2)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE})  
  include_directories(${CMAKE_CURRENT_SOURCE_DIR})
  include_directories("/usr/include/libxml2")
  
  create_sbl_program(example_molecular_potential_energy_BLN) 
  create_sbl_program(example_molecular_potential_energy) 
    
endif()
