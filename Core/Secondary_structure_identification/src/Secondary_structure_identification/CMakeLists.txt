cmake_minimum_required(VERSION 3.16)
project(Secondary_structure_identification)

set(SBL_USE_LIBS RapidXML CGAL MPFR GMP Boost cifpp)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-sse-dssp)
  endif()
endif()
