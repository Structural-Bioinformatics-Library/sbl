cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL MPFR GMP Boost)
find_package(SBL)

if ( SBL_FOUND )

  include(${SBL_USE_FILE}) 

  create_sbl_program(example_without_module)
  create_sbl_program(example_module_simple)
  create_sbl_program(example_module_optional)
  create_sbl_program(example_module_with_file_loader)
  create_sbl_program(example_module_with_collection)
  create_sbl_program(example_module_with_condition)

endif()
