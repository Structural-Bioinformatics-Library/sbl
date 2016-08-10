project(Space_filling_model_interface_finder)

cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost)
find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE}) 
  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_application(sbl-bif-chainsW-atomic)
    create_sbl_application(sbl-bif-domainsW-atomic)
  endif()

endif()
