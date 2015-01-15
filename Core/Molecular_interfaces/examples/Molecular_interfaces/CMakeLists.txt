cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE}) 

  create_sbl_program(example_molecular_interfaces_builder)
  create_sbl_program(example_molecular_interfaces_VMD_draw)
  create_sbl_program(example_molecular_interfaces_serialize)
  create_sbl_program(example_molecular_interfaces_module)

endif()
