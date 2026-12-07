cmake_minimum_required(VERSION 3.16)
project(Point_cloud_rigid_registration_3)

set(SBL_USE_LIBS CGAL Eigen Boost MPFR GMP)
set(SBL_USE_OPT_LIBS Gromacs)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-align-point-clouds-3)
  endif()
endif()
