project(Conformational_ensemble_analysis)

cmake_minimum_required(VERSION 2.6)

if(BUILD_STATIC_SBL)
  set(SBL_USE_LIBS ESBTL CGAL Eigen Boost)
else()
  set(SBL_USE_LIBS ESBTL CGAL Gromacs Eigen Boost)
endif()

find_package(SBL)

if(SBL_FOUND)

  include( ${SBL_USE_FILE} )
  create_sbl_application(sbl-conf-ensemble-analysis-lrmsd)
  create_sbl_application(sbl-conf-ensemble-analysis-euclid)
  
endif()

