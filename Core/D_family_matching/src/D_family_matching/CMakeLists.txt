project(Clustering_comparison)

set(SBL_USE_LIBS ESBTL CGAL Boost MPFR GMP)

find_package(SBL)

if ( SBL_FOUND )
  include(${SBL_USE_FILE})

  create_sbl_application(sbl-cmp-clust-dfam)
  create_sbl_application(sbl-cmp-clust-VI)

endif()
