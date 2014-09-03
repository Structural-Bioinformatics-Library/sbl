project(Space_filling_model_surface_volume)

cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL)
find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE}) 
  create_single_source_sbl_application(sbl-vorlume-txt)
  create_single_source_sbl_application(sbl-vorlume-pdb)
  create_single_source_sbl_application(sbl-vorlume-pdb-whole-output)

endif()
