project(SUBDOMAIN)

CMAKE_MINIMUM_REQUIRED(VERSION 3.12)
#add_definitions(-std=c++11)
set(CMAKE_CXX_STANDARD 14)
set(SBL_USE_LIBS ESBTL CGAL Boost MPFR GMP)
find_package(SBL)

if ( SBL_FOUND )
  include(${SBL_USE_FILE})

  create_sbl_application(sbl-rmsd-flexible-proteins-apurva)  
  create_sbl_application(sbl-rmsd-flexible-proteins-kpax)  
  create_sbl_application(sbl-rmsd-flexible-conformations)  
  create_sbl_application(sbl-rmsd-flexible-motifs)

endif()
