set(SBL_USE_LIBS CGAL MPFR GMP Boost Eigen cifpp)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if(SBL_UNIT_TESTS)
    enable_testing()

    create_sbl_program(test_Molecular_covalent_structure_loader)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data/)

    add_test(test_Molecular_covalent_structure_loader test_Molecular_covalent_structure_loader.exe "${DATA_DIR}")
  endif()

endif()
