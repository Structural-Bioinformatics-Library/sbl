project(Morse_Smale_Witten_chain_complex)

cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL Eigen Boost)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE}) 
  create_sbl_application(sbl-MSW-chain-complex-lrmsd) 
  create_sbl_application(sbl-MSW-chain-complex-euclid) 
  create_sbl_application(sbl-MSW-chain-complex-reversed-lrmsd) 
  create_sbl_application(sbl-MSW-chain-complex-reversed-euclid) 

endif()
