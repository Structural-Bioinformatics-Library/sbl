set(SBL_USE_LIBS CGAL MPFR GMP Boost)
set(SBL_USE_OPT_LIBS MPFI)

find_package(SBL)
find_package(MPFI)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_UNIT_TESTS)

    create_sbl_program(test_molecular_coordinates_utilities)
    add_test(test_molecular_coordinates_utilities test_molecular_coordinates_utilities.exe)

  endif()
endif()
