set(SBL_USE_LIBS RapidXML CGAL MPFR GMP Boost cifpp)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)
    create_sbl_program(example_molecular_potential_energy_BLN)
    create_sbl_program(example_molecular_potential_energy_charmm)
    create_sbl_program(example_molecular_potential_energy_amber)
    create_sbl_program(example_molecular_potential_energy_Martini)
    create_sbl_program(example_molecular_potential_energy_numerical_gradient_BLN)
    create_sbl_program(example_molecular_potential_energy_gradient_BLN)
    create_sbl_program(example_molecular_potential_energy_gradient_amber)
    #create_sbl_program(example_molecular_potential_energy_numerical_hessian_amber)
    #create_sbl_program(example_molecular_potential_energy_hessian_amber)
    #
    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    add_test(example_molecular_potential_energy_charmm_ala5 example_molecular_potential_energy_charmm.exe "${DATA_DIR}/ala5.pdb" "${DATA_DIR}/charmm36.xml")
    add_test(example_molecular_potential_energy_Martini_ala5 example_molecular_potential_energy_Martini.exe "${DATA_DIR}/ala5.pdb" "${DATA_DIR}/martini.xml")
    add_test(example_molecular_potential_energy_amber_ala5 example_molecular_potential_energy_amber.exe "${DATA_DIR}/ala5.pdb" "${DATA_DIR}/amber.xml")
    add_test(example_molecular_potential_energy_gradient_amber_ala5 example_molecular_potential_energy_gradient_amber.exe "${DATA_DIR}/ala5.pdb" "${DATA_DIR}/amber.xml")
    add_test(example_molecular_potential_energy_BLN example_molecular_potential_energy_BLN.exe "${DATA_DIR}/bln.txt" "${DATA_DIR}/bln.xml")
    add_test(example_molecular_potential_energy_gradient_BLN example_molecular_potential_energy_gradient_BLN.exe "${DATA_DIR}/bln.txt" "${DATA_DIR}/bln.xml")
    add_test(example_molecular_potential_energy_numerical_gradient_BLN example_molecular_potential_energy_numerical_gradient_BLN.exe "${DATA_DIR}/bln.txt" "${DATA_DIR}/bln.xml")
    #  add_test(example_molecular_potential_energy_hessian_amber_ala5 example_molecular_potential_energy_hessian_amber.exe "${DATA_DIR}/ala5.pdb" ${DATA_DIR}/amber.xml")
    #  add_test(example_molecular_potential_energy_numerical_hessian_amber_ala5 example_molecular_potential_energy_numerical_hessian_amber.exe "${DATA_DIR}/ala5.pdb" ${DATA_DIR}/amber.xml")
    #
  endif()
endif()
