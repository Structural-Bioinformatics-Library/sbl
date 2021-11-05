cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost)
find_package(SBL)

if ( SBL_FOUND )

  include(${SBL_USE_FILE}) 
  create_sbl_program(example_disulfide_bonds_finder)
  create_sbl_program(example_salt_bridges_finder)

endif()
