cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS RapidXML ESBTL CGAL MPFR GMP Boost)

find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})  
  
  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-protein-info) 
    create_sbl_application(sbl-protein-ramachandran) 
  endif()
endif()

