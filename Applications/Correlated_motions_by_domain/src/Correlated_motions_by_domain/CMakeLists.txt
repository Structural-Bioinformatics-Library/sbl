cmake_minimum_required(VERSION 3.16)
project(Correlated_motions_by_domain)

set(SBL_USE_LIBS CGAL MPFR GMP Boost SeqAn cifpp Eigen)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-comodo-domainsW-atomic)
  endif()
endif()
