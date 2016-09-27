cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost)
find_package(SBL)

if ( SBL_FOUND )

  include(${SBL_USE_FILE}) 
  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(example_alpha_complex_of_molecular_model)
    create_sbl_program(example_unfixed_alpha_complex_of_molecular_model)
    create_sbl_program(example_alpha_complex_of_molecular_model_with_union_find)
    create_sbl_program(example_alpha_complex_of_molecular_model_VMD_view)
    create_sbl_program(example_alpha_complex_of_molecular_model_module)
  endif()

endif()
