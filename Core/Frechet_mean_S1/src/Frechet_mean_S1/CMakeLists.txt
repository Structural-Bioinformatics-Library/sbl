cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost)
set(SBL_USE_OPT_LIBS Gromacs MPFI)

find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})
  if(NOT SBL_MISSING_DEPENDENCIES)
      if(EXPERIMENTS)
          set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -DEXPERIMENTS")
          create_sbl_application(sbl-Frechet-mean-using-interval-NT)
      else()
        create_sbl_application(sbl-Frechet-mean-using-interval-NT)
        create_sbl_application(sbl-Frechet-mean-using-real-value-NT)
      endif()
  endif()
endif()

