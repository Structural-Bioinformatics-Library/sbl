cmake_minimum_required(VERSION 2.6)

set(LP_SOLVE $ENV{LP_SOLVE})
if(LP_SOLVE)
else()
    message(FATAL_ERROR "LP_SOLVE does not exist, please define this environment variable to the path to the lp_solve executable.")
endif()

set(SBL_USE_LIBS CGAL Eigen Boost MPFR GMP)
find_package(SBL)

if(SBL_FOUND)

  include( ${SBL_USE_FILE} )
  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_application(sbl-energy-landscape-comparison-lrmsd)
    create_sbl_application(sbl-energy-landscape-comparison-euclid)
  endif()

endif()

