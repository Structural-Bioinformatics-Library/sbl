cmake_minimum_required(VERSION 3.16)
project(Molecular_potential_energy)

set(SBL_USE_LIBS RapidXML CGAL MPFR GMP Boost cifpp)
set(SBL_USE_OPT_LIBS LBFGSpp Eigen) # needed by sbl-minimize-potential-energy only
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-energy-BLN)
    create_sbl_application(sbl-energy-charmm)
    create_sbl_application(sbl-energy-amber)
    if(LBFGSpp_FOUND AND Eigen_FOUND)
      create_sbl_application(sbl-minimize-potential-energy)
    else()
      message(STATUS "sbl-minimize-potential-energy not built: it needs LBFGSpp and Eigen")
    endif()
  endif()
endif()
