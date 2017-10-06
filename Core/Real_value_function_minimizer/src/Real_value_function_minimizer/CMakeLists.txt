cmake_minimum_required(VERSION 2.6)

set(CMAKE_CXX_FLAGS "-std=c++1y")
set(SBL_USE_LIBS LBFGSpp LibXml2 ESBTL CGAL Boost Eigen MPFR GMP)
#set(SBL_USE_OPT_LIBS Ipopt OpenMP)
find_package(SBL)

if(NOT BUILD_STATIC_SBL)
  
  if (SBL_FOUND)
    
    include( ${SBL_USE_FILE} )
    
    if(NOT SBL_MISSING_DEPENDENCIES)
      create_sbl_application(sbl-bln-quencher)
      create_sbl_application(sbl-amber-quencher)
      create_sbl_application(sbl-charmm-quencher)
    endif()
 
  endif()
endif()

