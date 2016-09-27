cmake_minimum_required(VERSION 2.6)


set(SBL_USE_LIBS CGAL MPFI MPFR GMP Boost)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE}) 

  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(test_spherical_kernel_extension_3)
    add_test(test_spherical_kernel_extension_3 test_spherical_kernel_extension_3.exe)

    include(CTest)
  endif()

endif()
