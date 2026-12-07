cmake_minimum_required(VERSION 3.16)
project(Space_filling_model_surface_volume)

set(SBL_USE_LIBS CGAL MPFR GMP Boost Eigen cifpp)
find_package(SBL)

if(SBL_FOUND)
  include(${SBL_USE_FILE})

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-vorlume-txt)
    create_sbl_application(sbl-vorlume-pdb)
    create_sbl_application(sbl-vorlume-pdb-whole-output)
    create_sbl_application(sbl-vorlume-pdb-sse)
  endif()
endif()
