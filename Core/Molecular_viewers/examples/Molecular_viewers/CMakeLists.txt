cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS CGAL Boost MPFR GMP)
find_package(SBL)

if ( SBL_FOUND )

  include(${SBL_USE_FILE}) 
  create_sbl_program(example_VMD_viewer_sphere_3)
  create_sbl_program(example_PyMOL_viewer_sphere_3)
  create_sbl_program(example_VMD_viewer_point_3)
  create_sbl_program(example_PyMOL_viewer_point_3)

endif()
