project(Space_filling_model_interface)

cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE}) 
  create_single_source_sbl_application(sbl-intervor-loaded-labels-atomic) 
  create_single_source_sbl_application(sbl-intervor-ABW-atomic) 
  create_single_source_sbl_application(sbl-intervor-ABW-coarse-grain-one-per-residue) 
  create_single_source_sbl_application(sbl-intervor-ABW-coarse-grain-two-per-residue) 
  create_single_source_sbl_application(sbl-intervor-IGAgW-atomic) 
  create_single_source_sbl_application(sbl-intervor-IGAgW-coarse-grain-one-per-residue) 
  create_single_source_sbl_application(sbl-intervor-IGAgW-coarse-grain-two-per-residue) 
  create_single_source_sbl_application(sbl-intervor-IGAgW-fine-grained-atomic)

endif()
