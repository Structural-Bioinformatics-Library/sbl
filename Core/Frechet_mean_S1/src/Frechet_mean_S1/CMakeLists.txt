project(Frechet_mean_S1)
cmake_minimum_required(VERSION 3.12)
set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON) 

set(SBL_USE_LIBS CGAL MPFR GMP Boost)
set(SBL_USE_OPT_LIBS MPFI)

find_package(SBL)
find_package(Thread)
if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
      create_sbl_application(sbl-Frechet-mean-using-exact-predicates)
      create_sbl_application(sbl-Frechet-mean-using-inexact-predicates)
  endif()
endif()
