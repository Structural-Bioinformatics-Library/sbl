cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS ESBTL CGAL Eigen Boost MPFR GMP)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE})
  
  create_sbl_application(sbl-knn-regressor-angular)
  create_sbl_application(sbl-knn-regressor-euclidean)

endif()

