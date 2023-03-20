project(SUBDOMAIN)

set(SBL_USE_LIBS CGAL Boost MPFR GMP)

find_package(cifpp)

find_package(SBL)

if ( SBL_FOUND )
  include(${SBL_USE_FILE})

  create_sbl_application(sbl-rmsd-flexible-proteins-apurva)  
  create_sbl_application(sbl-rmsd-flexible-proteins-kpax)  
  create_sbl_application(sbl-rmsd-flexible-conformations)
  create_sbl_application(sbl-rmsd-flexible-motifs)
  target_link_libraries(sbl-rmsd-flexible-motifs.exe cifpp::cifpp)

endif()
