cmake_minimum_required(VERSION 2.6)

set(CMAKE_CXX_FLAGS "-std=c++1y")
set(SBL_USE_LIBS RapidXML ESBTL CGAL MPFR GMP Boost)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE})  
  
  create_sbl_program(example_molecular_potential_energy_BLN) 
  create_sbl_program(example_molecular_potential_energy_gradient_BLN)
  create_sbl_program(example_molecular_potential_energy_numerical_gradient_BLN)
  create_sbl_program(example_molecular_potential_energy_hessian_BLN) 
  create_sbl_program(example_molecular_potential_energy_numerical_hessian_BLN)
  create_sbl_program(example_molecular_potential_energy_amber) 
  create_sbl_program(example_molecular_potential_energy_numerical_gradient_amber)
  create_sbl_program(example_molecular_potential_energy_gradient_amber) 
  create_sbl_program(example_molecular_potential_energy_hessian_amber) 
  create_sbl_program(example_molecular_potential_energy_numerical_hessian_amber) 
  create_sbl_program(example_molecular_potential_energy_charmm) 
  create_sbl_program(example_molecular_potential_energy_gradient_charmm)
  create_sbl_program(example_molecular_potential_energy_hessian_charmm) 
  create_sbl_program(example_molecular_potential_energy_Martini)

    
endif()
