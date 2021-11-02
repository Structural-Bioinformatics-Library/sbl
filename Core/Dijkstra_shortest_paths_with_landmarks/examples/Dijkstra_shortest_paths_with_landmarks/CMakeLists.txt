cmake_minimum_required(VERSION 3.12)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})  

  create_sbl_program(example_dijkstra_shortest_paths_with_landmarks)

endif()
