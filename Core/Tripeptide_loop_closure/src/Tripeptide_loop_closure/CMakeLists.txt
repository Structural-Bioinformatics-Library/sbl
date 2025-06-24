project(Tripeptide_loop_closure)

cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS CGAL Eigen Boost MPFR GMP cifpp)
set(SBL_USE_OPT_LIBS MPFI)
find_package(SBL)
find_package(MPFI) 

if(SBL_FOUND)

  include(${SBL_USE_FILE}) 
  if(NOT SBL_MISSING_DEPENDENCIES)
    # create_sbl_application(sbl-tripeptide-loop-closure-legacy)
    create_sbl_application(sbl-tripeptide-loop-closure)

  endif()
endif()
