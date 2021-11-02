cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})  
  create_sbl_program(test_canonize_conformation)
  add_test(test_canonize_conformation test_canonize_conformation.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/ala5.pdb" "${CMAKE_CURRENT_SOURCE_DIR}/data/pdb.txt" "1")  
  include(CTest)
  
endif()
