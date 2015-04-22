cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL Eigen MPFR GMP Boost)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})  
  create_sbl_program(example_point_cloud_rigid_registration_3)
  create_sbl_program(example_point_cloud_rigid_registration_3_against_one)

else()

  message(STATUS "This program requires the SBL, and will not be compiled.")

endif()
