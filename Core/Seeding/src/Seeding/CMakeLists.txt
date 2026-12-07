cmake_minimum_required(VERSION 3.16)
project(Seeding)

set(SBL_USE_LIBS CGAL Boost Eigen)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-seeding-euclidian)
  endif()
endif()
