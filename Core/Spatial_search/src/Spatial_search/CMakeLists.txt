cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL Eigen Boost MPFR GMP)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE})
  
  create_sbl_program(sbl-nearest-neighbour-regressor-angular)
  create_sbl_program(sbl-nearest-neighbour-regressor-euclidian)


endif()

