project(Corralated_motions_by_domain)

cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS CGAL MPFR GMP Boost Seqan cifpp)
find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE}) 
  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-comodo-domainsW-atomic)
  endif()

endif()
