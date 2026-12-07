set(SBL_USE_LIBS RapidXML CGAL MPFR GMP Boost cifpp)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)
    create_sbl_program(example_biomolecular_complex)
    create_sbl_program(example_biomolecular_complex_docking)
    create_sbl_program(example_biomolecular_complex_several_complexes)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../../data)
    set(MCS_DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../../../Molecular_covalent_structure/data)
    set(ENERGY_DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../../../Molecular_potential_energy/data)
    add_test(example_biomolecular_complex_2lyz example_biomolecular_complex.exe "${DATA_DIR}/2lyz-two-chains.pdb")
    add_test(example_biomolecular_complex_5i9f example_biomolecular_complex.exe "${MCS_DATA_DIR}/5i9f.pdb")
    add_test(example_biomolecular_complex_1igt example_biomolecular_complex.exe "${DATA_DIR}/1igt.pdb")
    add_test(example_biomolecular_complex_several_complexes_1igt_5i9f example_biomolecular_complex_several_complexes.exe "${DATA_DIR}/1igt.pdb" "${MCS_DATA_DIR}/5i9f.pdb")
    add_test(example_biomolecular_complex_docking_ala5 example_biomolecular_complex_docking.exe "${DATA_DIR}/ala5-dimer-X.pdb" "${DATA_DIR}/ala5-dimer-Y-as-X.pdb" "${ENERGY_DATA_DIR}/force-fields/amber-ff14sb.xml")
  endif()
endif()
