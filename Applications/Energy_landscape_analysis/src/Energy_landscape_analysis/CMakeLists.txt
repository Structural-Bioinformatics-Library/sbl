cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL Eigen Boost)
find_package(SBL)

if(SBL_FOUND)

  include( ${SBL_USE_FILE} )
  create_sbl_application(sbl-energy-landscape-analysis-lrmsd)
  create_sbl_application(sbl-energy-landscape-analysis-euclid)

endif()

