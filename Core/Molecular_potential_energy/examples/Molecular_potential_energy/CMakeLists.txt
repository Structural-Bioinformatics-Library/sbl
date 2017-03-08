cmake_minimum_required(VERSION 2.6)

set(CMAKE_CXX_FLAGS "-std=c++11")
set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost LibXml2)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE})  
  
  create_sbl_program(example_molecular_potential_energy_BLN) 
  create_sbl_program(example_molecular_potential_energy_charmm) 
  create_sbl_program(example_molecular_potential_energy_amber) 
  create_sbl_program(example_molecular_potential_energy_Martini)
    
endif()
