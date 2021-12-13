cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS CGAL MPFR GMP Boost)
find_package(SBL)

if ( SBL_FOUND )

  include(${SBL_USE_FILE}) 

  create_sbl_program(example_workflow_spatial_search)
  create_sbl_program(example_loader_spatial_search)
  create_sbl_program(example_collection_spatial_search)
  create_sbl_program(example_conditional_spatial_search)

endif()
