cmake_minimum_required(VERSION 2.6)

set(CMAKE_CXX_FLAGS "-std=c++1y")
set(SBL_USE_LIBS RapidXML ESBTL CGAL MPFR GMP Boost)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE})  
  
  create_sbl_program(test_molecular_potential_energy_BLN) 
  create_sbl_program(test_molecular_potential_energy_charmm) 
  create_sbl_program(test_molecular_potential_energy_amber) 
  create_sbl_program(test_molecular_potential_energy_Martini)
  create_sbl_program(test_molecular_potential_energy_numerical_gradient_BLN)
  create_sbl_program(test_molecular_potential_energy_gradient_BLN)
  create_sbl_program(test_molecular_potential_energy_gradient_amber) 
    
  add_test(test_molecular_potential_energy_charmm_ala5 test_molecular_potential_energy_charmm.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/ala5.pdb" "${CMAKE_CURRENT_SOURCE_DIR}/data/ala5.txt" "${CMAKE_CURRENT_SOURCE_DIR}/data/charmm.xml")
  add_test(test_molecular_potential_energy_Martini_ala5 test_molecular_potential_energy_Martini.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/ala5.pdb" "${CMAKE_CURRENT_SOURCE_DIR}/data/ala5.txt" "${CMAKE_CURRENT_SOURCE_DIR}/data/martini.xml")
  add_test(test_molecular_potential_energy_amber_ala5 test_molecular_potential_energy_amber.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/ala5.pdb" "${CMAKE_CURRENT_SOURCE_DIR}/data/ala5.txt" "${CMAKE_CURRENT_SOURCE_DIR}/data/amber.xml")
  add_test(test_molecular_potential_energy_gradient_amber_ala5 test_molecular_potential_energy_gradient_amber.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/ala5.pdb" "${CMAKE_CURRENT_SOURCE_DIR}/data/ala5.txt" "${CMAKE_CURRENT_SOURCE_DIR}/data/amber.xml")
  add_test(test_molecular_potential_energy_BLN test_molecular_potential_energy_BLN.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/bln.txt" "${CMAKE_CURRENT_SOURCE_DIR}/data/bln.xml")
  add_test(test_molecular_potential_energy_gradient_BLN test_molecular_potential_energy_gradient_BLN.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/bln.txt" "${CMAKE_CURRENT_SOURCE_DIR}/data/bln.xml")
  add_test(test_molecular_potential_energy_numerical_gradient_BLN test_molecular_potential_energy_numerical_gradient_BLN.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/bln.txt" "${CMAKE_CURRENT_SOURCE_DIR}/data/bln.xml")

  include(CTest)
endif()
