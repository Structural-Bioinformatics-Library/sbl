cmake_minimum_required(VERSION 3.16)
project(Real_value_function_minimizer)

set(SBL_USE_LIBS LBFGSpp RapidXML CGAL Boost Eigen MPFR GMP cifpp)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-quencher-bln)
    create_sbl_application(sbl-quencher-amber)
    create_sbl_application(sbl-quencher-charmm)
  endif()
endif()
