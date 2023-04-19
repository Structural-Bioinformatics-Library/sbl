set(SBL_USE_LIBS CGAL Eigen MPFR GMP Boost)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)
    create_sbl_program(example_nearest_neighbors_graph_builder)
    create_sbl_program(example_nearest_neighbors_graph_builder_with_edge_weight)
    create_sbl_program(example_compute_mst_from_nng)

    add_test(example_nearest_neighbors_graph_builder example_nearest_neighbors_graph_builder.exe)
    add_test(example_nearest_neighbors_graph_builder_with_edge_weight example_nearest_neighbors_graph_builder_with_edge_weight.exe)
    add_test(example_compute_mst_from_nng example_compute_mst_from_nng.exe)

  endif()
endif()
