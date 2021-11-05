cmake_minimum_required(VERSION 3.12)


set(SBL_USE_LIBS CGAL MPFR GMP Boost)
set(SBL_USE_OPT_LIBS MPFI)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE}) 

  create_sbl_program(test_spherical_kernel_extension_3)
  add_test(test_spherical_kernel_extension_3 test_spherical_kernel_extension_3.exe)

  include(CTest)

endif()
