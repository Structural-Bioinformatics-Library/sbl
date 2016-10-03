cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS LP_SOLVE CGAL Eigen Boost MPFR GMP)
find_package(SBL)

if(SBL_FOUND)

  include( ${SBL_USE_FILE} )
  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_application(sbl-energy-landscape-comparison-lrmsd)
    create_sbl_application(sbl-energy-landscape-comparison-euclid)
  endif()

endif()

