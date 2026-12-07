set(SBL_USE_LIBS RapidXML CGAL MPFR GMP Boost cifpp)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)
    create_sbl_program(example_molecular_potential_energy_basic)
    create_sbl_program(example_molecular_potential_energy_amber)
    create_sbl_program(example_molecular_potential_energy_gradient_amber)
    create_sbl_program(example_molecular_potential_energy_multiple_structures_amber)
    create_sbl_program(example_molecular_potential_energy_BLN)
    create_sbl_program(example_molecular_potential_energy_gradient_BLN)
    create_sbl_program(example_molecular_potential_energy_Martini)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../../data)
    add_test(example_molecular_potential_energy_basic_ala5 example_molecular_potential_energy_basic.exe "${DATA_DIR}/pdb/ala5.pdb" "${DATA_DIR}/force-fields/amber-ff14sb.xml")
    add_test(example_molecular_potential_energy_amber_ala5 example_molecular_potential_energy_amber.exe "${DATA_DIR}/pdb/ala5.pdb" "${DATA_DIR}/force-fields/amber-ff14sb.xml")
    add_test(example_molecular_potential_energy_gradient_amber_ala5 example_molecular_potential_energy_gradient_amber.exe "${DATA_DIR}/pdb/ala5.pdb" "${DATA_DIR}/force-fields/amber-ff14sb.xml")
    add_test(example_molecular_potential_energy_multiple_structures_amber_ala5 example_molecular_potential_energy_multiple_structures_amber.exe "${DATA_DIR}/pdb/ala5.pdb" "${DATA_DIR}/force-fields/amber-ff14sb.xml")
    add_test(example_molecular_potential_energy_BLN example_molecular_potential_energy_BLN.exe "${DATA_DIR}/bln.txt" "${DATA_DIR}/force-fields/bln69.xml")
    add_test(example_molecular_potential_energy_gradient_BLN example_molecular_potential_energy_gradient_BLN.exe "${DATA_DIR}/bln.txt" "${DATA_DIR}/force-fields/bln69.xml")
    add_test(example_molecular_potential_energy_Martini_ala5 example_molecular_potential_energy_Martini.exe "${DATA_DIR}/pdb/ala5.pdb" "${DATA_DIR}/force-fields/martini.xml")
  endif()
endif()
