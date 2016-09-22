project(Minimal_oriented_spanning_forest)

cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL Boost)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE}) 
  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_application(sbl-minimal-oriented-spanning-forest)
  endif()

endif()
