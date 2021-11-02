project( Kmeans)

CMAKE_MINIMUM_REQUIRED(VERSION 3.12)
#add_definitions(-std=c++11)
set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON) 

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
