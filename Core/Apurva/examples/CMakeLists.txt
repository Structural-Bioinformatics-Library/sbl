set(SBL_USE_LIBS CGAL MPFR GMP Boost)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})

  if(SBL_INTEGRATION_TESTS)
    create_sbl_program(example_apurva)

    add_test(example_apurva example_apurva.exe)

  endif()
endif()
