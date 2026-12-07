set(SBL_USE_LIBS Boost)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)
    create_sbl_program(example_container_of_containers_iterator)

    add_test(example_container_of_containers_iterator example_container_of_containers_iterator.exe)

  endif()
endif()
