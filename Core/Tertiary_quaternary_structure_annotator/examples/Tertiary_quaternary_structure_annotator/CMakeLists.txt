cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost)
find_package(SBL)

if ( SBL_FOUND )

  include(${SBL_USE_FILE}) 
  create_sbl_program(example_tertiary_quaternary_structure_annotator_chains)
  create_sbl_program(example_tertiary_quaternary_structure_annotator_domains)
  create_sbl_program(example_tertiary_quaternary_structure_annotator_module)

endif()
