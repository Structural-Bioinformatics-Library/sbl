project(Space_filling_model_packing)

cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE}) 
  create_single_source_sbl_application(sbl-vorpack-ABW)
  create_single_source_sbl_application(sbl-vorpack-ABW-one-partner)

endif()
