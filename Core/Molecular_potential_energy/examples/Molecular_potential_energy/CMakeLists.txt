cmake_minimum_required(VERSION 3.12)
#set(CMAKE_CXX_FLAGS "-std=c++1y")
set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON) 


set(SBL_USE_LIBS RapidXML ESBTL CGAL MPFR GMP Boost)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE})  
  
  create_sbl_program(example_molecular_potential_energy_BLN) 
  create_sbl_program(example_molecular_potential_energy_charmm) 
  create_sbl_program(example_molecular_potential_energy_amber) 
  create_sbl_program(example_molecular_potential_energy_Martini)
  create_sbl_program(example_molecular_potential_energy_numerical_gradient_BLN)
  create_sbl_program(example_molecular_potential_energy_numerical_gradient_amber)
  create_sbl_program(example_molecular_potential_energy_gradient_BLN)
  create_sbl_program(example_molecular_potential_energy_gradient_amber) 
  create_sbl_program(example_molecular_potential_energy_gradient_charmm)
  # create_sbl_program(example_molecular_potential_energy_hessian_amber) 
  # create_sbl_program(example_molecular_potential_energy_numerical_hessian_amber)
    
endif()
