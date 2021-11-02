cmake_minimum_required(VERSION 3.12)
#set(CMAKE_CXX_FLAGS "-std=c++1y")
set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON) 

set(SBL_USE_LIBS CGAL Ipopt LBFGSpp Eigen Boost MPFR GMP)
#set(SBL_USE_OPT_LIBS OpenMP)
find_package(SBL)

if (SBL_FOUND)

  include( ${SBL_USE_FILE} )
  
  create_sbl_program(example_quencher_ipopt)
  create_sbl_program(example_quencher_lbfgs)
 
endif()

