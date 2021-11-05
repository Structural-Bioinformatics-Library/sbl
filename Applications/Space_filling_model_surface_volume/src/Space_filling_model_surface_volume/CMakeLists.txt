project(Space_filling_model_surface_volume)

cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost Eigen)
find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})
  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-vorlume-txt)
    create_sbl_application(sbl-vorlume-pdb)
    create_sbl_application(sbl-vorlume-pdb-whole-output)
    create_sbl_application(sbl-vorlume-pdb-sse)
  endif()

endif()
