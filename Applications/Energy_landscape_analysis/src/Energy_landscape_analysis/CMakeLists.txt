cmake_minimum_required(VERSION 3.16)
project(Energy_landscape_analysis)

set(SBL_USE_LIBS CGAL Eigen Boost)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-energy-landscape-analysis-graph-star)
    create_sbl_application(sbl-energy-landscape-analysis-lrmsd)
    create_sbl_application(sbl-energy-landscape-analysis-euclid)
  endif()
endif()
