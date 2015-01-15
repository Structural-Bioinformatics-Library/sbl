cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE}) 

  create_sbl_program(test_molecular_interfaces_builder)
  create_sbl_program(test_molecular_interfaces_VMD_draw)
  create_sbl_program(test_molecular_interfaces_serialize)
  create_sbl_program(test_molecular_interfaces_module)

  file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*pdb")
  foreach(f ${TEST_DATA_SET})
    string(REGEX REPLACE ".pdb" "_partners.txt" PARTNERS_FILE ${f})
    file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/data/${PARTNERS_FILE}" PDB_PARTNERS)
    list(GET PDB_PARTNERS 0 PDB_PARTNER_A)
    list(GET PDB_PARTNERS 1 PDB_PARTNER_B)
    add_test(test_molecular_interfaces_builder_${f}_${PDB_PARTNER_A}_${PDB_PARTNER_B} test_molecular_interfaces_builder.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}" "${PDB_PARTNER_A}" "${PDB_PARTNER_B}")
    add_test(test_molecular_interfaces_VMD_draw_${f}_${PDB_PARTNER_A}_${PDB_PARTNER_B} test_molecular_interfaces_VMD_draw.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}" "${PDB_PARTNER_A}" "${PDB_PARTNER_B}")
    add_test(test_molecular_interfaces_serialize_${f}_${PDB_PARTNER_A}_${PDB_PARTNER_B} test_molecular_interfaces_serialize.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}" "${PDB_PARTNER_A}" "${PDB_PARTNER_B}")
    add_test(test_molecular_interfaces_module_${f}_${PDB_PARTNER_A}_${PDB_PARTNER_B} test_molecular_interfaces_module.exe -f "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}" -P "${PDB_PARTNER_A}" -P "${PDB_PARTNER_B}" -v -o -l)
  endforeach()

  include(CTest)

endif()
