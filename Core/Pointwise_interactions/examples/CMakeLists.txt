set(SBL_USE_LIBS CGAL MPFR GMP Boost cifpp)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)
    create_sbl_program(example_salt_bridges_finder)
    create_sbl_program(example_disulfide_bonds_finder)
    
    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    file(GLOB TEST_DATA_SET RELATIVE "${DATA_DIR}" "${DATA_DIR}/*.pdb")
    foreach(f ${TEST_DATA_SET})
      add_test(example_salt_bridges_finder_${f} example_salt_bridges_finder.exe "${DATA_DIR}/${f}")
      add_test(example_disulfide_bonds_finder_${f} example_disulfide_bonds_finder.exe "${DATA_DIR}/${f}")
    endforeach()

  endif()
endif()
