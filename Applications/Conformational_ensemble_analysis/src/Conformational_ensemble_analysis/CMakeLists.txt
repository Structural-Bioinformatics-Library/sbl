cmake_minimum_required(VERSION 3.16)
project(Conformational_ensemble_analysis)

set(SBL_USE_LIBS CGAL Eigen Boost MPFR GMP cifpp)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-conf-ensemble-analysis-lrmsd)
    create_sbl_application(sbl-conf-ensemble-analysis-euclid)
    create_sbl_application(sbl-conf-ensemble-kmeanspp)
  endif()
endif()
