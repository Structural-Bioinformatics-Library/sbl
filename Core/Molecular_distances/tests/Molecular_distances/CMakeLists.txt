cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS CGAL Boost Eigen)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})  

  create_sbl_program(test_least_RMSD_cartesian)
  create_sbl_program(test_squared_RMSD_internal_distance)
  
  add_test(test_least_RMSD_cartesian test_least_RMSD_cartesian.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/p1.txt" "${CMAKE_CURRENT_SOURCE_DIR}/data/p2.txt")
  add_test(test_squared_RMSD_internal_distance test_squared_RMSD_internal_distance.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/p1.txt" "${CMAKE_CURRENT_SOURCE_DIR}/data/p2.txt")
  include(CTest)

endif()
