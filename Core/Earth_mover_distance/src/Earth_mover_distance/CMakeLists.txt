project(Earth_mover_distance)

CMAKE_MINIMUM_REQUIRED(VERSION 2.6)

set(LP_SOLVE $ENV{LP_SOLVE})
if(LP_SOLVE)
else()
    message(FATAL_ERROR "LP_SOLVE does not exist, please define this environment variable to the path to the lp_solve executable.")
endif()


set(SBL_USE_LIBS CGAL MPFR GMP Boost)
find_package(SBL)

if ( SBL_FOUND )
  include(${SBL_USE_FILE})

  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_application(sbl-transition-graph-from-voronoi-diagram)  
    create_sbl_application(sbl-emd-wp-euclid)
    create_sbl_application(sbl-emd-graph-euclid)
#    create_sbl_application(sbl-emd-tg-euclid)
#    create_sbl_application(sbl-emd-tg-lrmsd)
  endif()
  
else()
  
    message(STATUS "This program requires the CGAL and Boost libraries, and will not be compiled.")
  
endif()
