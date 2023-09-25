set(SBL_USE_LIBS CGAL Ipopt LBFGSpp Eigen Boost MPFR GMP)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)
    create_sbl_program(example_quencher_ipopt)
    create_sbl_program(example_quencher_lbfgs)

    add_test(example_quencher_ipopt example_quencher_ipopt.exe 10 10)
    add_test(example_quencher_lbfgs example_quencher_lbfgs.exe 10 10)

  endif()
endif()
