project(Spectrus)

set(SBL_USE_LIBS RapidXML ESBTL CGAL MPFR GMP Boost)

find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})  
	  
  if(NOT SBL_MISSING_DEPENDENCIES)
  
    create_sbl_application(sbl-spectrus) 
    create_sbl_application(sbl-spectral)
    create_sbl_application(sbl-spectrus-no-enm)

    create_sbl_application(test)
  endif()
endif()

