cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS CGAL Ipopt LBFGSpp Eigen Boost MPFR GMP)

find_package(SBL)

if (SBL_FOUND)

  include( ${SBL_USE_FILE} )
  
  create_sbl_program(example_quencher_ipopt)
  create_sbl_program(example_quencher_lbfgs)
 
endif()

