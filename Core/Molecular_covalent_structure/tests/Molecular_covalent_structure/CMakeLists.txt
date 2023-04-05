set(SBL_USE_LIBS CGAL MPFR GMP Boost cifpp)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_program(test_molecular_covalent_structure)
    create_sbl_program(test_Molecular_covalent_structure_loader)
  endif()

endif()
