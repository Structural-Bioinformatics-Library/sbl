cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS CGAL  Boost Eigen)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})  

  create_sbl_program(example_RMSD_cartesian_3)
  create_sbl_program(example_least_RMSD_cartesian)
  create_sbl_program(example_angular_distance)
  create_sbl_program(example_squared_RMSD_internal_distance)
  create_sbl_program(example_external_distance)
endif()
