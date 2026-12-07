set(SBL_USE_LIBS CGAL MPFR GMP Boost)

set(SBL_USE_OPT_LIBS MPFI)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)
    create_sbl_program(example_union_of_balls_surface_volume_3)
    create_sbl_program(example_union_of_balls_surface_volume_3_serialize)
    create_sbl_program(example_union_of_balls_surface_volume_3_module)
    #create_sbl_program(example_union_of_balls_surface_volume_3_cavities)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    file(GLOB TEST_DATA_SET RELATIVE "${DATA_DIR}" "${DATA_DIR}/*")
    foreach(f ${TEST_DATA_SET})
      add_test(example_union_of_balls_surface_volume_3_${f} example_union_of_balls_surface_volume_3.exe "${DATA_DIR}/${f}")
      #add_test(example_union_of_balls_surface_volume_3_cavities_${f} example_union_of_balls_surface_volume_3_cavities.exe "${DATA_DIR}/${f}")
      add_test(example_union_of_balls_surface_volume_3_serialize_${f} example_union_of_balls_surface_volume_3_serialize.exe "${DATA_DIR}/${f}")
      add_test(example_union_of_balls_surface_volume_3_module_${f} example_union_of_balls_surface_volume_3_module.exe -f "${DATA_DIR}/${f}" -v -l)
    endforeach()

  endif()
endif()
