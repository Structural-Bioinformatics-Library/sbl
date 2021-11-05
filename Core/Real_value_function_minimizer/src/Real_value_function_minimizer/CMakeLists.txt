cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS LBFGSpp RapidXML ESBTL CGAL Boost Eigen MPFR GMP)

find_package(SBL)

if (SBL_FOUND)
    
  include( ${SBL_USE_FILE} )
    
  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-quencher-bln)
    create_sbl_application(sbl-quencher-amber)
    create_sbl_application(sbl-quencher-charmm)
  endif()
 
endif()


