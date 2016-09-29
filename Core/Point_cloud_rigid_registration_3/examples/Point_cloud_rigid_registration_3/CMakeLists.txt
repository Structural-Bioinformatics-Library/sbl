cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL Eigen MPFR GMP Boost)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})  
  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(example_point_cloud_rigid_registration_3)
  endif()

else()

  message(STATUS "This program requires the SBL, and will not be compiled.")

endif()
