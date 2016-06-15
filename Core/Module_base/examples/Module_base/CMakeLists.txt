cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL MPFR GMP Boost)
find_package(SBL)

if ( SBL_FOUND )

  include(${SBL_USE_FILE}) 

  create_sbl_program(example_workflow_spatial_search)
  create_sbl_program(example_loader_spatial_search)
  create_sbl_program(example_hello_world)
  create_sbl_program(example_module_hello_world)
  create_sbl_program(example_workflow_hello_world)
  create_sbl_program(example_hello_world_occurrences)
  create_sbl_program(example_workflow_hello_world_occurrences)
  create_sbl_program(example_loader_hello_world_occurrences)
  create_sbl_program(example_collection_hello_world_occurrences)
  #create_sbl_program(example_without_module)
  #create_sbl_program(example_module_simple)
  #create_sbl_program(example_module_optional)
  #create_sbl_program(example_module_with_file_loader)
  #create_sbl_program(example_module_with_collection)
  #create_sbl_program(example_module_with_condition)

endif()
