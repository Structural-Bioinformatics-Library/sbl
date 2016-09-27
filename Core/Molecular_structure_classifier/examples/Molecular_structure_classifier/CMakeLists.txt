cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE}) 

  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(example_molecular_structure_traits)
    create_sbl_program(example_molecular_structure_classifier)
    create_sbl_program(example_molecular_structure_classifier_module)

  endif()
endif()

