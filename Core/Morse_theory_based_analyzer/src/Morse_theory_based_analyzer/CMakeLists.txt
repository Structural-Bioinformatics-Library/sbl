project(Morse_theory_based_analyzer)

cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS ESBTL CGAL Eigen Boost MPFR GMP)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE}) 
  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-Morse-theory-based-analyzer-nng-angular-density-neighbors) 
    create_sbl_application(sbl-Morse-theory-based-analyzer-nng-euclid-density-gauss) 
    create_sbl_application(sbl-Morse-theory-based-analyzer-nng-euclid) 
    create_sbl_application(sbl-Morse-theory-based-analyzer-wg) 
    create_sbl_application(sbl-Morse-theory-based-analyzer-vwg)
  endif()
endif()
