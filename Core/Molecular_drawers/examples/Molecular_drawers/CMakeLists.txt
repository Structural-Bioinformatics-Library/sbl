cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL)
find_package(SBL)

if ( SBL_FOUND )

  include(${SBL_USE_FILE}) 
  create_sbl_program(example_VMD_drawer_sphere_3)
  create_sbl_program(example_PyMOL_drawer_sphere_3)
  create_sbl_program(example_VMD_drawer_point_3)
  create_sbl_program(example_PyMOL_drawer_point_3)

endif()
