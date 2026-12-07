cmake_minimum_required(VERSION 3.16)
project(Frechet_mean_S1)

set(SBL_USE_LIBS CGAL MPFR GMP Boost)
set(SBL_USE_OPT_LIBS MPFI)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-Frechet-mean-using-exact-predicates)
    create_sbl_application(sbl-Frechet-mean-using-inexact-predicates)
  endif()
endif()
