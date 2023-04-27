project(Space_filling_model_interface_finder)

cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS CGAL MPFR GMP Boost cifpp)
find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE}) 
  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-bif-chainsW-atomic)
    create_sbl_application(sbl-bif-domainsW-atomic)
  endif()

endif()
