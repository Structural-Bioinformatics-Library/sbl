cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE}) 

  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(test_molecular_model_classifier_for_alpha_complex)
    
    file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*pdb")
    foreach(f ${TEST_DATA_SET})
      string(REGEX REPLACE ".pdb" "_partners.txt" PARTNERS_FILE ${f})
      file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/data/${PARTNERS_FILE}" PDB_PARTNERS)
      list(GET PDB_PARTNERS 0 PDB_PARTNER_A)
      list(GET PDB_PARTNERS 1 PDB_PARTNER_B)
      add_test(test_molecular_model_classifier_for_alpha_complex_${f} test_molecular_model_classifier_for_alpha_complex.exe ${CMAKE_CURRENT_SOURCE_DIR}/data/${f} "${PDB_PARTNER_A}" "${PDB_PARTNER_B}")
    endforeach()

    include(CTest)
  endif()

endif()
