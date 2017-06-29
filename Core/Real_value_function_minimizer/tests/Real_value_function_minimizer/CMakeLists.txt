cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL Ipopt Boost MPFR GMP)
#set(SBL_USE_OPT_LIBS OpenMP)
find_package(SBL)

if (SBL_FOUND)

  include( ${SBL_USE_FILE} )
  
  create_sbl_program(test_quencher)
  add_test(test_quencher test_quencher.exe 10 10)
  
  include(CTest)
  
 
endif()

