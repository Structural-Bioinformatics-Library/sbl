project(Morse_Smale_Witten_chain_complex)

cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL Eigen Boost)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE}) 
  create_sbl_application(sbl-Morse-theory-based-analyzer-lrmsd) 
  create_sbl_application(sbl-Morse-theory-based-analyzer-euclid) 
  create_sbl_application(sbl-Morse-theory-based-analyzer-reversed-lrmsd) 
  create_sbl_application(sbl-Morse-theory-based-analyzer-reversed-euclid) 

endif()
