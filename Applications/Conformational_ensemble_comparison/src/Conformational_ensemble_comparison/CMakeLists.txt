project(Conformational_ensemble_comparison)

cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS CGAL Eigen Boost MPFR GMP cifpp)
find_package(SBL)

if(SBL_FOUND)

  include( ${SBL_USE_FILE} )
  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-conf-ensemble-comparison-lrmsd)
    create_sbl_application(sbl-conf-ensemble-comparison-euclid)
  endif()
  
endif()

