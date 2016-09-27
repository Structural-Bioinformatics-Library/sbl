cmake_minimum_required(VERSION 2.6)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})  

  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(example_dijkstra_shortest_paths_with_landmarks)

  endif()
endif()
