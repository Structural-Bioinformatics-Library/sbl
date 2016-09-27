cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL Eigen)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})  

  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(test_least_RMSD_cartesian)
    create_sbl_program(test_squared_RMSD_internal_distance)
    
    add_test(test_least_RMSD_cartesian test_least_RMSD_cartesian.exe)
    add_test(test_squared_RMSD_internal_distance test_squared_RMSD_internal_distance.exe)
    include(CTest)
  endif()

endif()
