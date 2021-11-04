cmake_minimum_required(VERSION 3.12)

#set(SBL_USE_LIBS CGAL Ipopt Boost MPFR GMP)
set(SBL_USE_LIBS CGAL Ipopt LBFGSpp Eigen Boost MPFR GMP)
#set(SBL_USE_OPT_LIBS OpenMP)
find_package(SBL)

if (SBL_FOUND)

  include( ${SBL_USE_FILE} )
  
  create_sbl_program(test_quencher_ipopt)
  create_sbl_program(test_quencher_lbfgs)
  
  add_test(test_quencher test_quencher.exe 10 10)
  add_test(test_quencher test_quencher_lbfgs.exe 10 10)
  
  include(CTest)
  
 
endif()

