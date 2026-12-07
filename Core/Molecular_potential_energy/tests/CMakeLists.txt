set(SBL_USE_LIBS RapidXML CGAL MPFR GMP Boost cifpp)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_UNIT_TESTS)

    create_sbl_program(test_molecular_potential_energy_non_regression)
    create_sbl_program(test_molecular_potential_energy_multiple_structures)
    create_sbl_program(test_molecular_potential_energy_nucleic_acids)
    # Timings, not a test (no add_test): see benchmark_molecular_potential_energy.cpp
    create_sbl_program(benchmark_molecular_potential_energy)
    # Bounds checks of operator[] of the standard containers (the parameter tables are indexed
    # without checks in the energy terms), active even with NDEBUG
    target_compile_definitions(test_molecular_potential_energy_non_regression.exe PRIVATE _GLIBCXX_ASSERTIONS)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data/)
    add_test(test_molecular_potential_energy_non_regression_amber test_molecular_potential_energy_non_regression.exe "${DATA_DIR}" amber)
    add_test(test_molecular_potential_energy_non_regression_amber_ff19sb test_molecular_potential_energy_non_regression.exe "${DATA_DIR}" amber-ff19sb)
    add_test(test_molecular_potential_energy_non_regression_charmm test_molecular_potential_energy_non_regression.exe "${DATA_DIR}" charmm)
    add_test(test_molecular_potential_energy_nucleic_acids test_molecular_potential_energy_nucleic_acids.exe "${DATA_DIR}")
    add_test(test_molecular_potential_energy_multiple_structures test_molecular_potential_energy_multiple_structures.exe "${DATA_DIR}pdb/ala5.pdb" "${DATA_DIR}pdb/ala5-dimer.pdb" "${DATA_DIR}force-fields/amber-ff14sb.xml")

  endif()
endif()
