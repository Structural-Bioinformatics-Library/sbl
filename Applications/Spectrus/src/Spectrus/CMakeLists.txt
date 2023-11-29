project(Spectrus)

set(SBL_USE_LIBS RapidXML cifpp CGAL MPFR GMP Boost)

find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})  
	  
  if(NOT SBL_MISSING_DEPENDENCIES)
  
    create_sbl_application(sbl-spectrus) 
    create_sbl_application(sbl-spectral)
    create_sbl_application(sbl-generate-prefactor)
    create_sbl_application(sbl-test-lut)

    create_sbl_application(sbl-mrf)
  endif()
endif()

