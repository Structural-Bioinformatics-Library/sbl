cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE})  
  create_sbl_program(example_molecular_primitive_internal_coordinates)
  create_sbl_program(example_molecular_cartesian_coordinates)
  create_sbl_program(example_molecular_cartesian_coordinates_with_rigid_bodies)
  create_sbl_program(Average_Torsion_Difference)
  create_sbl_program(internal_coordinates_extractor)
  create_sbl_program(example_dimension_analysis)
endif()

