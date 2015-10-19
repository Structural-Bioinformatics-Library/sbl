cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL BLN Ipopt Boost)
#set(SBL_USE_LIBS ESBTL CGAL BLN Ipopt Boost OpenMP)
find_package(SBL)

if (SBL_FOUND)

  include( ${SBL_USE_FILE} )
  
  create_sbl_application(sbl-bln-quencher)
 
endif()

