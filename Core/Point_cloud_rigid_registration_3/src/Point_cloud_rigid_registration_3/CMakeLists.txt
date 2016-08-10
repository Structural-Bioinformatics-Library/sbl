cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL Gromacs Eigen Boost)
find_package(SBL)

if(SBL_FOUND)
  
  include(${SBL_USE_FILE})
  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_application(sbl-align-point-clouds-3)
  endif()
endif()
