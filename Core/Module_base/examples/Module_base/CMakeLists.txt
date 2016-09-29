cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL MPFR GMP Boost)
find_package(SBL)

if ( SBL_FOUND )

  include(${SBL_USE_FILE}) 

  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(example_workflow_spatial_search)
    create_sbl_program(example_loader_spatial_search)
    create_sbl_program(example_collection_spatial_search)
    create_sbl_program(example_conditional_spatial_search)
  endif()

endif()
