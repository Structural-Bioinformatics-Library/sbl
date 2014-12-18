project(Morse_theory_based_analyzer)

cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL Eigen Boost)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE}) 
  create_sbl_application(sbl-Morse-theory-based-analyzer-conf-angular-density) 
  create_sbl_application(sbl-Morse-theory-based-analyzer-conf-lrmsd-density) 
  create_sbl_application(sbl-Morse-theory-based-analyzer-conf-angular-density-gauss) 
  create_sbl_application(sbl-Morse-theory-based-analyzer-conf-lrmsd-density-gauss) 
  create_sbl_application(sbl-Morse-theory-based-analyzer-nng-euclid) 
  create_sbl_application(sbl-Morse-theory-based-analyzer-nng-euclid-reversed) 
  create_sbl_application(sbl-Morse-theory-based-analyzer-wg) 
  create_sbl_application(sbl-Morse-theory-based-analyzer-wg-reversed) 

endif()
