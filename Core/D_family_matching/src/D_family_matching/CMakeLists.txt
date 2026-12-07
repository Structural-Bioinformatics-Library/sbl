cmake_minimum_required(VERSION 3.16)
project(D_family_matching)

set(SBL_USE_LIBS CGAL Boost MPFR GMP)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-cmp-clust-dfam)
    create_sbl_application(sbl-cmp-clust-VI)
  endif()
endif()
