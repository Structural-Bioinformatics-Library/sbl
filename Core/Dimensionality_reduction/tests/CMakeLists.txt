set(SBL_USE_LIBS CGAL Eigen Boost MPFR GMP)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if(SBL_UNIT_TESTS)

    create_sbl_program(test_mds_classical)
    add_test(test_mds_classical test_mds_classical.exe)

    create_sbl_program(test_mds_landmark)
    add_test(test_mds_landmark test_mds_landmark.exe)

    create_sbl_program(test_mds_domain_object)
    add_test(test_mds_domain_object test_mds_domain_object.exe)

    create_sbl_program(test_mds_loaders)
    add_test(test_mds_loaders test_mds_loaders.exe)

  endif()
endif()
