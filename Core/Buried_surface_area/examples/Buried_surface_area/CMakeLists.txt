cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL MPFI MPFR GMP Boost)
find_package(SBL)

if ( SBL_FOUND )

  include(${SBL_USE_FILE}) 
  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(example_buried_surface_area_with_labels)
    create_sbl_program(example_buried_surface_area_with_labels_module)
    create_sbl_program(example_buried_surface_area_without_label)
    create_sbl_program(example_buried_surface_area_without_label_module)
  endif()
  
endif()
