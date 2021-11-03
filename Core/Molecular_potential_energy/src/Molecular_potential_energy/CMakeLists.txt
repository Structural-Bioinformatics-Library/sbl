cmake_minimum_required(VERSION 3.12)

# set(SBL_USE_LIBS SBL RapidXML ESBTL CGAL MPFR GMP Boost)
set(SBL_USE_LIBS RapidXML ESBTL CGAL MPFR GMP Boost)

find_package(SBL)

if(SBL_FOUND)
  
  include(${SBL_USE_FILE})  
  
  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-energy-BLN) 
    create_sbl_application(sbl-energy-charmm) 
    create_sbl_application(sbl-energy-amber) 
    ## create_sbl_application(sbl-hessian-amber) 
  endif()
endif()

