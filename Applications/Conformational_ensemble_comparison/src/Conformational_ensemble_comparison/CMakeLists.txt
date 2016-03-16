project(Conformational_ensemble_comparison)

cmake_minimum_required(VERSION 2.6)

if(BUILD_STATIC_SBL)
  set(SBL_USE_LIBS ESBTL CGAL Eigen Boost OpenMP)
else()
  set(SBL_USE_LIBS ESBTL CGAL Gromacs Eigen Boost OpenMP)
endif()

find_package(SBL)

if(SBL_FOUND)

  include( ${SBL_USE_FILE} )
  create_sbl_application(sbl-conf-ensemble-comparison-lrmsd)
  create_sbl_application(sbl-conf-ensemble-comparison-euclid)
  
endif()

