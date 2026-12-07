cmake_minimum_required(VERSION 3.16)
project(Spatial_search)

set(SBL_USE_LIBS CGAL Eigen Boost MPFR GMP)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-knn-regressor-angular)
    create_sbl_application(sbl-knn-regressor-euclidean)
  endif()
endif()
