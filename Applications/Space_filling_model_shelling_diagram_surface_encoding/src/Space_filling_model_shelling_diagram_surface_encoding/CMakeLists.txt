project(Space_filling_model_shelling_diagram_surface_encoding)

cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL)
find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE}) 

  create_single_source_sbl_application(sbl-vorshell-bp-ABW-atomic)
  create_single_source_sbl_application(sbl-vorshell-bp-IGAgW-atomic)
  create_single_source_sbl_application(sbl-vorshell-bp-IGAgW-fine-grained-atomic)
  create_single_source_sbl_application(sbl-vorshell-bp-IGAgW-fine-grained-atomic-outside-interface)


endif()
