cmake_minimum_required(VERSION 2.6)

find_package(SBL CGAL MPFR GMP Boost)
if(SBL_FOUND)

  include(${SBL_USE_FILE})  

#  create_sbl_program(test_molecular_covalent_structure)

#  file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*")
#  foreach(f ${TEST_DATA_SET})
#    add_test(test_molecular_covalent_structure_${f}  test_molecular_covalent_structure.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
#  endforeach()

  include(CTest)

endif()
