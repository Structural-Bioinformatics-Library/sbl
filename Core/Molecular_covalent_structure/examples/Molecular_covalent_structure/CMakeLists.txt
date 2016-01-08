cmake_minimum_required(VERSION 2.6)

find_package(SBL CGAL MPFR GMP Boost)

if(SBL_FOUND)

  include(${SBL_USE_FILE})  

  #create_sbl_program(example_molecular_covalent_structure)

endif()
