set(SBL_USE_LIBS Boost)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_UNIT_TESTS)

    # The PDB files are copies of Loop_sampling demo/prod structures, shipped here so that the package
    # is self-contained; the references are mkdssp 4.5.5 outputs.
    set(PDB_DIR ${CMAKE_CURRENT_SOURCE_DIR}/data/)
    set(REFERENCE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/data/)

    # The program under test, built from ../src/Secondary_structure_identification.
    set(SBL_SSE_DSSP_EXE
      "${CMAKE_BINARY_DIR}/Core/Secondary_structure_identification/src/Secondary_structure_identification/sbl-sse-dssp.exe"
      CACHE FILEPATH "sbl-sse-dssp.exe, run by test_sse_dssp4")

    create_sbl_program(test_sse_dssp4)
    add_test(test_sse_dssp4 test_sse_dssp4.exe "${SBL_SSE_DSSP_EXE}" "${PDB_DIR}" "${REFERENCE_DIR}")

  endif()
endif()
