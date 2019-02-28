cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL Eigen Boost MPFR GMP)
set(SBL_USE_OPT_LIBS Gromacs)
find_package(SBL)

if(SBL_FOUND)
  
  include(${SBL_USE_FILE})
  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-alpha-complex-of-molecular-model)
  endif()
  
endif()
