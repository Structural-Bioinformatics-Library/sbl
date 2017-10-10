cmake_minimum_required(VERSION 2.6)

#skip if static compilation
if(NOT BUILD_STATIC_SBL)
  

set(CMAKE_CXX_FLAGS "-std=c++1y")
set(SBL_USE_LIBS RapidXML ESBTL CGAL MPFR GMP Boost)
find_package(SBL)

if(SBL_FOUND)
  
  include(${SBL_USE_FILE})  
  
  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-energy-BLN) 
    create_sbl_application(sbl-energy-charmm) 
    create_sbl_application(sbl-energy-amber) 
  endif()
endif()

