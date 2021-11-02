cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost)
set(SBL_USE_OPT_LIBS MPFI)
find_package(SBL)

if ( SBL_FOUND )

  include(${SBL_USE_FILE}) 
  create_sbl_program(example_buried_surface_area_with_labels)
  create_sbl_program(example_buried_surface_area_with_labels_module)
  create_sbl_program(example_buried_surface_area_without_label)
  create_sbl_program(example_buried_surface_area_without_label_module)
  
endif()
