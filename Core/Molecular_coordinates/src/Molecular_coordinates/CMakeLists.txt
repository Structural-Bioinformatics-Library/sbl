cmake_minimum_required(VERSION 3.16)
project(Molecular_coordinates)

set(SBL_USE_LIBS CGAL MPFR GMP Boost RapidXML cifpp)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-coordinates-file-converter)
    create_sbl_application(sbl-cartesian-internal-converter)
  endif()
endif()
