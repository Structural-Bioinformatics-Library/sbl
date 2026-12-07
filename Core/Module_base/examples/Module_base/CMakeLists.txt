set(SBL_USE_LIBS CGAL MPFR GMP Boost)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)

    create_sbl_program(example_workflow_spatial_search)
    create_sbl_program(example_loader_spatial_search)
    create_sbl_program(example_collection_spatial_search)
    create_sbl_program(example_conditional_spatial_search)

    add_test(example_workflow_spatial_search_${f} example_workflow_spatial_search.exe)
    add_test(example_loader_spatial_search_${f} example_loader_spatial_search.exe)
    add_test(example_collection_spatial_search_${f} example_collection_spatial_search.exe)
    add_test(example_conditional_spatial_search_${f} example_conditional_spatial_search.exe)

  endif()
endif()
