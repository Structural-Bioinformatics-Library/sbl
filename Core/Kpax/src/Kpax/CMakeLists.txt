project(KPAX)

CMAKE_MINIMUM_REQUIRED(VERSION 2.6)
add_definitions(-std=c++11)
set(SBL_USE_LIBS ESBTL CGAL Boost MPFR GMP)
set(CMAKE_C_FLAGS_DEBUG "-DMY_DEBUG")
find_package(SBL)

if ( SBL_FOUND )
  include(${SBL_USE_FILE})
  
  create_sbl_application(sbl-kpax)
  create_sbl_application(sbl-iterative-apurva)
  
endif()
