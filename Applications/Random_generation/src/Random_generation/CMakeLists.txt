project(Random_generation)
cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL Boost GMP)
find_package(SBL)

if ( SBL_FOUND )

  include(${SBL_USE_FILE})
  
  create_sbl_program(sbl-transition-graph-from-voronoi-diagram-2)  
  
endif()
