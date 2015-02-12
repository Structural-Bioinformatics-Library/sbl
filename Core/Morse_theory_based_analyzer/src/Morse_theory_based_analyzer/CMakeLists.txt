project(Morse_theory_based_analyzer)

cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL Eigen Boost)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE}) 
  create_sbl_application(sbl-Morse-theory-based-analyzer-nng-angular-density-neighbors) 
  create_sbl_application(sbl-Morse-theory-based-analyzer-nng-angular-density-gauss) 
  create_sbl_application(sbl-Morse-theory-based-analyzer-nng-angular-density-sphere) 
  create_sbl_application(sbl-Morse-theory-based-analyzer-nng-angular-density-distance) 
  create_sbl_application(sbl-Morse-theory-based-analyzer-nng-euclid-density-gauss) 
  create_sbl_application(sbl-Morse-theory-based-analyzer-nng-euclid-density-sphere) 
  create_sbl_application(sbl-Morse-theory-based-analyzer-nng-euclid-density-distance) 
  create_sbl_application(sbl-Morse-theory-based-analyzer-nng-euclid) 
  create_sbl_application(sbl-Morse-theory-based-analyzer-wg) 
  create_sbl_application(sbl-Morse-theory-based-analyzer-vwg) 

endif()
