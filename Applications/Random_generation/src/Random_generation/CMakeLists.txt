cmake_minimum_required(VERSION 3.16)
project(Random_generation)

set(SBL_USE_LIBS CGAL Boost GMP)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-transition-graph-from-voronoi-diagram-2)
  endif()
endif()
