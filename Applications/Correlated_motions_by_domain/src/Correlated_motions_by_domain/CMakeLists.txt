project(Corralated_motions_by_domain)

cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost Seqan)
find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE}) 
  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-comodo-domainsW-atomic)
  endif()

endif()
