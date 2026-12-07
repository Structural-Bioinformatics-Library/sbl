set(SBL_USE_LIBS CGAL MPFR GMP Boost)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)
    create_sbl_program(example_spherical_kernel_extension_3)

    add_test(example_spherical_kernel_extension_3 example_spherical_kernel_extension_3.exe)

  endif()
endif()
