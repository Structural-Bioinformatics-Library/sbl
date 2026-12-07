set(SBL_USE_LIBS CGAL MPFR GMP Boost Eigen cifpp)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if(SBL_UNIT_TESTS)

    create_sbl_program(test_Protein_representation_loader)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data/)

    add_test(test_Protein_representation_loader test_Protein_representation_loader.exe "${DATA_DIR}")
  endif()

endif()
