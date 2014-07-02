cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL)
find_package(SBL)

if ( SBL_FOUND )

  include(${SBL_USE_FILE}) 

  create_single_source_sbl_program(example_alpha_complex_of_molecular_model)
  create_single_source_sbl_program(example_alpha_complex_of_molecular_model_with_union_find)

endif()
