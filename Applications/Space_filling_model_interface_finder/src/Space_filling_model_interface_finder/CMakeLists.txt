cmake_minimum_required(VERSION 3.16)
project(Space_filling_model_interface_finder)

set(SBL_USE_LIBS CGAL MPFR GMP Boost cifpp)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-bif-chainsW-atomic)
    create_sbl_application(sbl-bif-domainsW-atomic)
  endif()
endif()
