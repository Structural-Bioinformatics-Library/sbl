cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL MPFR GMP Boost)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})  

  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(example_triangulation_extension_3)
    create_sbl_program(example_triangulation_3_serialize)
    create_sbl_program(example_triangulation_3_VMD_view)
    create_sbl_program(example_Delaunay_triangulation_extension_3)
    create_sbl_program(example_regular_triangulation_3_VMD_view)
  endif()

endif()
