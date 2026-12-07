set(SBL_USE_LIBS CGAL MPFR GMP Boost cifpp)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if(SBL_INTEGRATION_TESTS)
    create_sbl_program(example_molecular_interfaces_builder)
    create_sbl_program(example_molecular_interfaces_serialize)
    create_sbl_program(example_molecular_interfaces_module)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    file(GLOB TEST_DATA_SET RELATIVE "${DATA_DIR}" "${DATA_DIR}/*.pdb")
    foreach(f ${TEST_DATA_SET})
      string(REGEX REPLACE ".pdb" "_partners.txt" PARTNERS_FILE ${f})
      file(STRINGS "${DATA_DIR}/${PARTNERS_FILE}" PDB_PARTNERS)
      list(GET PDB_PARTNERS 0 PDB_PARTNER_A)
      list(GET PDB_PARTNERS 1 PDB_PARTNER_B)
      add_test(example_molecular_interfaces_builder_${f}_${PDB_PARTNER_A}_${PDB_PARTNER_B} example_molecular_interfaces_builder.exe "${DATA_DIR}/${f}" "${PDB_PARTNER_A}" "${PDB_PARTNER_B}")
      add_test(example_molecular_interfaces_serialize_${f}_${PDB_PARTNER_A}_${PDB_PARTNER_B} example_molecular_interfaces_serialize.exe "${DATA_DIR}/${f}" "${PDB_PARTNER_A}" "${PDB_PARTNER_B}")
      add_test(example_molecular_interfaces_module_${f}_${PDB_PARTNER_A}_${PDB_PARTNER_B} example_molecular_interfaces_module.exe "${DATA_DIR}/${f}" "${PDB_PARTNER_A}" "${PDB_PARTNER_B}")
    endforeach()

  endif()
endif()
