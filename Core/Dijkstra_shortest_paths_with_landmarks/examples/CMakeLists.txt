set(SBL_USE_LIBS Boost)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})  

  if(SBL_INTEGRATION_TESTS)
    create_sbl_program(example_dijkstra_shortest_paths_with_landmarks)

    add_test(example_dijkstra_shortest_paths_with_landmarks  example_dijkstra_shortest_paths_with_landmarks.exe)

  endif()
endif()
