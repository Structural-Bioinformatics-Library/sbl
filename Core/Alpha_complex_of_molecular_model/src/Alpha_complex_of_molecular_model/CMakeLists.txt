cmake_minimum_required(VERSION 3.16)
project(Alpha_complex_of_molecular_model)

set(SBL_USE_LIBS CGAL Eigen Boost MPFR GMP cifpp)
set(SBL_USE_OPT_LIBS Gromacs)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-alpha-complex-of-molecular-model)
  endif()
endif()
