set(SBL_USE_LIBS CGAL MPFR GMP Boost)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)
    create_sbl_program(example_fixed_radius_near_neighbors)
    add_test(example_fixed_radius_near_neighbors example_fixed_radius_near_neighbors.exe)
    # Benchmark of the finders: a few minutes, not run by ctest
    create_sbl_program(example_fixed_radius_near_neighbors_benchmark)
  endif()
endif()
