set(SBL_USE_LIBS CGAL MPFR GMP Boost cifpp)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})

  if(SBL_INTEGRATION_TESTS)
    enable_testing()

    create_sbl_program(example_alignment_engine_sequences)
    create_sbl_program(example_alignment_engine_structures)
    create_sbl_program(example_alignment_sequences_module)
    create_sbl_program(example_alignment_structures_module)

    file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/../data" "${CMAKE_CURRENT_SOURCE_DIR}/../data/*.txt")
    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    foreach(f ${TEST_DATA_SET})
      file(STRINGS "${DATA_DIR}/${f}" PDB_PARTNERS)
      list(GET PDB_PARTNERS 0 PDB_PARTNER_A)
      list(GET PDB_PARTNERS 1 PDB_PARTNER_B)
      list(GET PDB_PARTNERS 2 PDB_PARTNER_CHAINS_A)
      list(GET PDB_PARTNERS 3 PDB_PARTNER_CHAINS_B)
      add_test(example_alignment_engine_sequences_${f} example_alignment_engine_sequences.exe "${DATA_DIR}/${PDB_PARTNER_A}" "${PDB_PARTNER_CHAINS_A}" "${DATA_DIR}/${PDB_PARTNER_B}" "${PDB_PARTNER_CHAINS_B}" "4")
      add_test(example_alignment_engine_structures_${f} example_alignment_engine_structures.exe "${DATA_DIR}/${PDB_PARTNER_A}" "${PDB_PARTNER_CHAINS_A}" "${DATA_DIR}/${PDB_PARTNER_B}" "${PDB_PARTNER_CHAINS_B}" "4")
      add_test(example_alignment_structures_module_${f} example_alignment_structures_module.exe "${DATA_DIR}/${PDB_PARTNER_A}" "${PDB_PARTNER_CHAINS_A}" "${DATA_DIR}/${PDB_PARTNER_B}" "${PDB_PARTNER_CHAINS_B}" "4")
      add_test(example_alignment_sequences_module_${f} example_alignment_sequences_module.exe "${DATA_DIR}/${PDB_PARTNER_A}" "${PDB_PARTNER_CHAINS_A}" "${DATA_DIR}/${PDB_PARTNER_B}" "${PDB_PARTNER_CHAINS_B}" "4")
    endforeach()

  endif()
endif()
