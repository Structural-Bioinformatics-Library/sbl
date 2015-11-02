project(Space_filling_model_shelling_diagram_surface_encoding)

cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost)
find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE}) 

  create_sbl_application(sbl-vorshell-bp-ABW-atomic)
    create_sbl_application(sbl-vorshell-bp-ABW-atomic-incomplete-pdb)
  create_sbl_application(sbl-vorshell-bp-IGAgW-atomic)
  create_sbl_application(sbl-vorshell-bp-IGAgW-fine-grained-atomic)
  create_sbl_application(sbl-vorshell-bp-IGAgW-fine-grained-atomic-outside-interface)


endif()
