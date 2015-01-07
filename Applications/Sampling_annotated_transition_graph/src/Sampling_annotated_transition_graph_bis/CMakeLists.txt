cmake_minimum_required(VERSION 2.6)

find_package(SBL)
if(BLN_QUENCHER)
  set(SBL_USE_LIBS ESBTL CGAL BLN Ipopt Boost)
else()
  set(SBL_USE_LIBS ESBTL CGAL Boost)
endif()

if (SBL_FOUND)

  include( ${SBL_USE_FILE} )
  
  create_single_source_sbl_application(sbl-transition-graph-builder-from-DB-of-critical-points)
#  create_single_source_sbl_application(sbl-transition-graph-builder-from-sampled-energy-landscape-lrmsd)
#  create_single_source_sbl_application(sbl-transition-graph-builder-from-sampled-energy-landscape-euclid)
  if(BLN_QUENCHER)
    create_single_source_sbl_application(sbl-bln-quencher)
  endif()
 
endif()

