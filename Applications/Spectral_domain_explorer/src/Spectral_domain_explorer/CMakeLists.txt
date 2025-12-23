project(Spectral_domain_explorer)

CMAKE_MINIMUM_REQUIRED(VERSION 3.12)

set(SBL_USE_LIBS RapidXML cifpp CGAL MPFR GMP Boost OpenMP)

find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})  
	  
  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-spectraldom) 
    create_sbl_application(sbl-spectraldom-generate-prefactor)
  endif()
endif()

