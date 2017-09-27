project(Clustering_comparison)

CMAKE_MINIMUM_REQUIRED(VERSION 2.6)
add_definitions(-std=c++11)
set(SBL_USE_LIBS ESBTL CGAL Boost MPFR GMP)
find_package(SBL)

if ( SBL_FOUND )
  include(${SBL_USE_FILE})
  
  create_sbl_application(sbl-d-family-matching)  
  create_sbl_application(sbl-d-family-matching-VI)

endif()
