project(Conformational_ensemble_comparison)

cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL Eigen Boost)
find_package(SBL)

if(SBL_FOUND)

  include( ${SBL_USE_FILE} )
  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_application(sbl-conf-ensemble-comparison-lrmsd)
    create_sbl_application(sbl-conf-ensemble-comparison-euclid)
  endif()
  
endif()

