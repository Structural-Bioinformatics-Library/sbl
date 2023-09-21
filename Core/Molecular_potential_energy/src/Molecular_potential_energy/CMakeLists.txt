set(SBL_USE_LIBS RapidXML CGAL MPFR GMP Boost cifpp)

find_package(SBL)

if(SBL_FOUND)
  
  include(${SBL_USE_FILE})  
  
  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-energy-BLN) 
    create_sbl_application(sbl-energy-charmm) 
    create_sbl_application(sbl-energy-amber)
  endif()

endif()

