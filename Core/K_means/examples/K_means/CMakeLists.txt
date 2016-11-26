project( Kmeans)

CMAKE_MINIMUM_REQUIRED(VERSION 2.6)
add_definitions(-std=c++11)
set(SBL_USE_LIBS ESBTL CGAL Boost)
find_package(SBL)

if ( SBL_FOUND )
  include(${SBL_USE_FILE})
  
  create_sbl_program(example_k_means_random)
  create_sbl_program(example_k_means_plus_plus)
  create_sbl_program(example_k_means_minimax)
  create_sbl_program(example_k_means_module)

endif()
