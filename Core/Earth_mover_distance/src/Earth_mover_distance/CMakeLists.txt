project(Earth_mover_distance)
set(CMAKE_CXX_STANDARD 20)

set(SBL_USE_LIBS CGAL MPFR GMP Boost SeqAn)
set(SBL_USE_OPT_LIBS LP_SOLVE)

find_package(SBL)
if ( SBL_FOUND )
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-emd-transition-graph-from-voronoi-diagram)  
    create_sbl_application(sbl-emd-wp-euclid)
    create_sbl_application(sbl-emd-wp-lrmsd)
    create_sbl_application(sbl-emd-graph-euclid)
    create_sbl_application(sbl-emd-graph-lrmsd)
    create_sbl_application(sbl-emd-tg-euclid)
    create_sbl_application(sbl-emd-tg-lrmsd)
    create_sbl_application(sbl-emd-sequences)
  endif()
  
endif()
