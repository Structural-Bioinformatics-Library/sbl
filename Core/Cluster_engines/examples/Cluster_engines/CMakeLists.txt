project( Kmeans)

CMAKE_MINIMUM_REQUIRED(VERSION 3.12)
#add_definitions(-std=c++11)
set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON) 


set(SBL_USE_LIBS ESBTL CGAL Boost)
find_package(SBL)

if ( SBL_FOUND )
  include(${SBL_USE_FILE})
  
  create_sbl_program(example_cluster_engine_k_means)  
  create_sbl_program(example_cluster_engine_Morse_theory_based)
  create_sbl_program(example_cluster_engine_module_k_means)
  create_sbl_program(example_cluster_engine_module_MTB)

endif()
