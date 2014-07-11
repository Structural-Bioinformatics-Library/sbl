cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL Eigen)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})  

  create_sbl_program(example_least_RMSD_cartesian)
  create_sbl_program(example_squared_RMSD_internal_distance)

endif()
