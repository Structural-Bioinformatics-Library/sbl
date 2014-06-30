cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL)
find_package(SBL)

if ( SBL_FOUND )

  include(${SBL_USE_FILE}) 

  create_single_source_sbl_program(example_module_simple)
  create_single_source_sbl_program(example_module_with_file_loader)
  create_single_source_sbl_program(example_module_with_multiples)
  create_single_source_sbl_program(example_module_with_automaton)

endif()
