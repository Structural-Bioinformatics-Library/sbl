project(Morse_theory_based_watershed_transform)

cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL Eigen)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE}) 
  create_single_source_sbl_application(sbl-watershed-transform-lrmsd) 
  create_single_source_sbl_application(sbl-watershed-transform-euclid) 

endif()
