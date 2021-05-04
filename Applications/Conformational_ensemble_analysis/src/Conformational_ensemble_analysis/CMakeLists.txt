project(Conformational_ensemble_analysis)

cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL Eigen Boost MPFR GMP)

find_package(SBL)

if(SBL_FOUND)

  include( ${SBL_USE_FILE} )
  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-conf-ensemble-analysis-lrmsd toto)
    create_sbl_application(sbl-conf-ensemble-analysis-euclid)
  endif()
  
endif()

