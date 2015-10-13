cmake_minimum_required(VERSION 2.6)

if(BLN_QUENCHER)
  set(SBL_USE_LIBS ESBTL CGAL BLN Ipopt Boost OpenMP)
else()
  set(SBL_USE_LIBS ESBTL CGAL Boost)
endif()
find_package(SBL)

if (SBL_FOUND)

  include( ${SBL_USE_FILE} )
  
  create_sbl_application(sbl-transition-graph-builder-from-sampled-energy-landscape-lrmsd)
  create_sbl_application(sbl-transition-graph-builder-from-sampled-energy-landscape-euclid)
  if(BLN_QUENCHER)
    create_sbl_application(sbl-bln-quencher)
  endif()
 
endif()

