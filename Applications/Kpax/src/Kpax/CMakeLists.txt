project(KPAX)

CMAKE_MINIMUM_REQUIRED(VERSION 3.12)

set(SBL_USE_LIBS CGAL Boost MPFR GMP cifpp seqan)
set(CMAKE_C_FLAGS_DEBUG "-DMY_DEBUG")
find_package(SBL)

if ( SBL_FOUND )
  include(${SBL_USE_FILE})

  create_sbl_application(sbl-kpax-iterative-alignment)

endif()
