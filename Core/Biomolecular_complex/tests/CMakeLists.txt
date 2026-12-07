cmake_minimum_required(VERSION 3.12)

project(Biomolecular_complex)
set(SBL_USE_LIBS RapidXML CGAL MPFR GMP Boost cifpp)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_UNIT_TESTS)

    create_sbl_program(test_biomolecular_complex_energy)

    set(COMPLEX_DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data/)
    set(ENERGY_DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../../Molecular_potential_energy/data/)

    add_test(test_biomolecular_complex_energy_amber test_biomolecular_complex_energy.exe "${COMPLEX_DATA_DIR}" "${ENERGY_DATA_DIR}" amber)
    add_test(test_biomolecular_complex_energy_charmm test_biomolecular_complex_energy.exe "${COMPLEX_DATA_DIR}" "${ENERGY_DATA_DIR}" charmm)
    add_test(test_biomolecular_complex_energy_amber_non_bonded test_biomolecular_complex_energy.exe "${COMPLEX_DATA_DIR}" "${ENERGY_DATA_DIR}" amber-non-bonded)
  endif()

endif()
