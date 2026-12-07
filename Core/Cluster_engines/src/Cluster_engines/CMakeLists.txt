cmake_minimum_required(VERSION 3.16)
project(Cluster_engines)

set(SBL_USE_LIBS CGAL Boost Eigen)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-cluster-k-means-euclid)
    create_sbl_application(sbl-cluster-k-means-euclid-eigen)
    create_sbl_application(sbl-cluster-k-means-torus)
    create_sbl_application(sbl-cluster-k-means-lrmsd)
    create_sbl_application(sbl-cluster-k-means-cosinedist)
    create_sbl_application(sbl-cluster-MTB-euclid)
  endif()
endif()
