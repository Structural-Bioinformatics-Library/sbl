set(SBL_USE_LIBS CGAL MPFR GMP Boost cifpp)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})  

  if(SBL_INTEGRATION_TESTS)
    create_sbl_program(example_molecular_covalent_structure)
    create_sbl_program(example_molecular_covalent_structure_mol)
    create_sbl_program(example_molecular_covalent_structure_constraints)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    file(GLOB TEST_DATA_SET RELATIVE "${DATA_DIR}" "${DATA_DIR}/*.pdb")
    foreach(f ${TEST_DATA_SET})
      add_test(example_molecular_covalent_structure_${f} example_molecular_covalent_structure.exe "${DATA_DIR}/${f}" "0")
    endforeach()

    file(GLOB TEST_DATA_SET RELATIVE "${DATA_DIR}" "${DATA_DIR}/*.mol")
    foreach(f ${TEST_DATA_SET})
      add_test(example_molecular_covalent_structure_mol_${f} example_molecular_covalent_structure_mol.exe "${DATA_DIR}/${f}" "0")
    endforeach()

  endif()
endif()
