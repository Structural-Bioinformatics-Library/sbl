cmake_minimum_required(VERSION 3.16)
project(Energy_landscape_comparison)

set(SBL_USE_LIBS CGAL Eigen Boost MPFR GMP)
set(SBL_USE_OPT_LIBS LP_SOLVE)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-energy-landscape-comparison-lrmsd)
    create_sbl_application(sbl-energy-landscape-comparison-euclid)
  endif()
endif()
