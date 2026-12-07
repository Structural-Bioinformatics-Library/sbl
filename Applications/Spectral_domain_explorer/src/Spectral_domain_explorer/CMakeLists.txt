cmake_minimum_required(VERSION 3.16)
project(Spectral_domain_explorer)

set(SBL_USE_LIBS RapidXML cifpp CGAL MPFR GMP Boost OpenMP Eigen)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-spectraldom)
    create_sbl_application(sbl-spectraldom-generate-prefactor)
  endif()
endif()
