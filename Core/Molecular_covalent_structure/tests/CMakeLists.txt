cmake_minimum_required(VERSION 3.12)

project(Molecular_covalent_structure)
set(SBL_USE_LIBS CGAL MPFR GMP Boost Eigen cifpp)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if(SBL_UNIT_TESTS)

    create_sbl_program(test_Molecular_covalent_structure_loader)
    create_sbl_program(test_Molecular_covalent_structure_loader_from_MOL)
    create_sbl_program(test_Molecular_covalent_structure_sub_structure)
    create_sbl_program(test_Molecular_covalent_structure_last_residue)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data/)

    add_test(test_Molecular_covalent_structure_loader test_Molecular_covalent_structure_loader.exe "${DATA_DIR}")
    add_test(test_Molecular_covalent_structure_loader_from_MOL test_Molecular_covalent_structure_loader_from_MOL.exe "${DATA_DIR}")
    add_test(test_Molecular_covalent_structure_sub_structure test_Molecular_covalent_structure_sub_structure.exe "${DATA_DIR}")
    add_test(test_Molecular_covalent_structure_last_residue test_Molecular_covalent_structure_last_residue.exe "${DATA_DIR}")
  endif()

endif()
