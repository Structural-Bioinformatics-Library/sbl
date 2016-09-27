cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE}) 

  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(test_alignment_engine_sequences)
    create_sbl_program(test_alignment_engine_structures)
    create_sbl_program(test_alignment_sequences_module)
    create_sbl_program(test_alignment_structures_module)

    file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*.txt")
    foreach(f ${TEST_DATA_SET})
      file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}" PDB_PARTNERS)
      list(GET PDB_PARTNERS 0 PDB_PARTNER_A)
      list(GET PDB_PARTNERS 1 PDB_PARTNER_B)
      list(GET PDB_PARTNERS 2 PDB_PARTNER_CHAINS_A)
      list(GET PDB_PARTNERS 3 PDB_PARTNER_CHAINS_B)
      add_test(test_alignment_engine_sequences_${f} test_alignment_engine_sequences.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${PDB_PARTNER_A}" "${PDB_PARTNER_CHAINS_A}" "${CMAKE_CURRENT_SOURCE_DIR}/data/${PDB_PARTNER_B}" "${PDB_PARTNER_CHAINS_B}" "4")
      add_test(test_alignment_engine_structures_${f} test_alignment_engine_structures.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${PDB_PARTNER_A}" "${PDB_PARTNER_CHAINS_A}" "${CMAKE_CURRENT_SOURCE_DIR}/data/${PDB_PARTNER_B}" "${PDB_PARTNER_CHAINS_B}" "4")
      add_test(test_alignment_structures_module_${f} test_alignment_structures_module.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${PDB_PARTNER_A}" "${PDB_PARTNER_CHAINS_A}" "${CMAKE_CURRENT_SOURCE_DIR}/data/${PDB_PARTNER_B}" "${PDB_PARTNER_CHAINS_B}" "4")
      add_test(test_alignment_sequences_module_${f} test_alignment_sequences_module.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${PDB_PARTNER_A}" "${PDB_PARTNER_CHAINS_A}" "${CMAKE_CURRENT_SOURCE_DIR}/data/${PDB_PARTNER_B}" "${PDB_PARTNER_CHAINS_B}" "4")
    endforeach()
    
    include(CTest)
  endif()

endif()
