set(SBL_USE_LIBS CGAL MPFR GMP Boost cifpp)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})

  if(SBL_INTEGRATION_TESTS)
    create_sbl_program(example_canonize_conformation)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    add_test(example_canonize_conformation example_canonize_conformation.exe "${DATA_DIR}/ala5.pdb" "1")
  endif()
endif()
