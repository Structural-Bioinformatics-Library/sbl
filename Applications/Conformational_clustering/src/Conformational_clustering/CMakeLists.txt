project(Conformational_clustering)

CMAKE_MINIMUM_REQUIRED(VERSION 2.6)

set(SBL_USE_LIBS Eigen CGAL)
find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})
  create_single_source_sbl_application(sbl-modeclust-euclid-2d) 

endif()

