cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost)
find_package(SBL)

if ( SBL_FOUND )

  include(${SBL_USE_FILE}) 
  create_sbl_program(test_salt_bridges_finder)
  create_sbl_program(test_disulfide_bonds_finder)

  file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*pdb")
  foreach(f ${TEST_DATA_SET})
    add_test(test_salt_bridges_finder_${f} test_salt_bridges_finder.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
    add_test(test_disulfide_bonds_finder_${f} test_disulfide_bonds_finder.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
  endforeach()
  
  include(CTest)
endif()
