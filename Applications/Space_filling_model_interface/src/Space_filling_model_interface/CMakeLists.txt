project(Space_filling_model_interface)

cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS CGAL MPFR GMP Boost cifpp)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE}) 

  if(NOT SBL_MISSING_DEPENDENCIES)
    create_sbl_application(sbl-intervor-domainsW-atomic) 
    create_sbl_application(sbl-intervor-ABW-atomic) 
    create_sbl_application(sbl-intervor-ABW-coarse-grain-one-per-residue) 
    create_sbl_application(sbl-intervor-ABW-coarse-grain-two-per-residue) 
    create_sbl_application(sbl-intervor-IGAgW-atomic) 
    create_sbl_application(sbl-intervor-IGAgW-coarse-grain-one-per-residue) 
    create_sbl_application(sbl-intervor-IGAgW-coarse-grain-two-per-residue)
  endif()

endif()
