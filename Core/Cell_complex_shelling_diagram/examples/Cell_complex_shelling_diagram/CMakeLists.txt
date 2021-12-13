cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS CGAL MPFR GMP Boost)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})  

  create_sbl_program(example_cell_complex_shelling_diagram_for_alpha_complex_3)  
  create_sbl_program(example_cell_complex_shelling_diagram_for_triangulation_2)


endif()
