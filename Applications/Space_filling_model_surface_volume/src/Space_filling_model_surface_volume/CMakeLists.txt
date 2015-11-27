project(Space_filling_model_surface_volume)

cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost)
find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE}) 
  create_sbl_application(sbl-vorlume-txt)
  create_sbl_application(sbl-vorlume-pdb)
  create_sbl_application(sbl-vorlume-pdb-whole-output)
  # create_sbl_application(sbl-vorlume-pdb-whole-output-incomplete-pdb)
  create_sbl_application(sbl-vorlume-pdb-sse)

endif()
