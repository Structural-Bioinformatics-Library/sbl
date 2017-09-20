project( Kmeans)

CMAKE_MINIMUM_REQUIRED(VERSION 2.6)
add_definitions(-std=c++11)
set(SBL_USE_LIBS ESBTL CGAL Boost)
find_package(SBL)

if ( SBL_FOUND )
  include(${SBL_USE_FILE})
  
  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-cluster-k-means-euclid)  
    create_sbl_application(sbl-cluster-k-means-lrmsd)  
    create_sbl_application(sbl-cluster-MTB-euclid)
  endif()

endif()
