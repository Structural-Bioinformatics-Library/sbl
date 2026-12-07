cmake_minimum_required(VERSION 3.16)
project(Tripeptide_loop_closure)

set(SBL_USE_LIBS CGAL Eigen Boost MPFR GMP cifpp)
set(SBL_USE_OPT_LIBS MPFI)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-tripeptide-loop-closure)
  endif()
endif()
