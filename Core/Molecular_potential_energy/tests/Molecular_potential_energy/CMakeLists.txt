cmake_minimum_required(VERSION 2.6)

set(CMAKE_CXX_FLAGS "-std=c++11")
set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost LibXml2)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE})  

  create_sbl_program(test_molecular_potential_energy)

  add_test(test_molecular_potential_energy_amber_1vfb test_molecular_potential_energy.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/pdb.txt" "${CMAKE_CURRENT_SOURCE_DIR}/data/amber.xml" "${CMAKE_CURRENT_SOURCE_DIR}/data/1vfb.pdb" "0.1")
  endforeach()

  include(CTest)

endif()
