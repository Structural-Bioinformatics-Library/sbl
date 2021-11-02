cmake_minimum_required(VERSION 3.12)
#set(CMAKE_CXX_FLAGS "-std=c++1y")
set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON) 


find_package(SBL)
#set(SBL_USE_LIBS RapidXML Ipopt LBFGSpp ESBTL CGAL Boost Eigen MPFR GMP)
set(SBL_USE_LIBS RapidXML LBFGSpp ESBTL CGAL Boost Eigen MPFR GMP)
#set(SBL_USE_OPT_LIBS Gromacs OpenMP)
set(SBL_USE_OPT_LIBS OpenMP)

if (SBL_FOUND)

  include( ${SBL_USE_FILE} )

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-landexp-BH-BLN)
    create_sbl_application(sbl-landexp-TRRT-BLN)
    create_sbl_application(sbl-landexp-hybrid-BH-TRRT-BLN)
    create_sbl_application(sbl-landexp-hybrid-BH-energy-filter-TRRT-BLN)
    #create_sbl_application(sbl-landexp-stratified-TRRT-BLN)
    create_sbl_application(sbl-landexp-BH-atomic)
    create_sbl_application(sbl-landexp-TRRT-atomic)
    create_sbl_application(sbl-landexp-hybrid-BH-TRRT-atomic)
    create_sbl_application(sbl-landexp-BH-Rastrigin)
    create_sbl_application(sbl-landexp-BH-trigo-terrain)
    create_sbl_application(sbl-landexp-TRRT-Rastrigin)
    create_sbl_application(sbl-landexp-TRRT-trigo-terrain)
    create_sbl_application(sbl-landexp-hybrid-BH-TRRT-Rastrigin)
    create_sbl_application(sbl-landexp-hybrid-BH-TRRT-trigo-terrain)
  endif()
endif()

