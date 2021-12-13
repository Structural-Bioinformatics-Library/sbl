cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS CGAL MPFR GMP Boost)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE})
  
  create_sbl_program(example_NN_linear_scan)
  create_sbl_program(example_NN_metric_tree)
  create_sbl_program(example_ANN_metric_space_LAESA)
  create_sbl_program(example_ANN_metric_space_proximity_forest)
  create_sbl_program(example_compare_exact_searches)
  #create_sbl_program(example_compare_naive_to_proximity_forest)

endif()

