project(Space_filling_model_interface_finder)

cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL MPFI MPFR GMP Boost)
find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE}) 
  create_sbl_application(sbl-bif-chains-atomic)
  create_sbl_application(sbl-bif-domains-atomic)

endif()
