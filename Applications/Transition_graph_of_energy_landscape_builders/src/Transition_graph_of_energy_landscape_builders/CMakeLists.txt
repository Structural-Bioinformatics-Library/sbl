cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL Boost)
find_package(SBL)

if (SBL_FOUND)

  include( ${SBL_USE_FILE} )
  
  create_sbl_application(sbl-transition-graph-builder-from-sampled-energy-landscape-lrmsd)
  create_sbl_application(sbl-transition-graph-builder-from-sampled-energy-landscape-euclid)
 
endif()

