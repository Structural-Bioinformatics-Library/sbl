set(SBL_USE_LIBS CGAL Eigen)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)
    create_sbl_program(example_rotation_3)

    add_test(example_rotation_3 example_rotation_3.exe)
  endif()
endif()
