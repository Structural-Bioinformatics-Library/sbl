set(SBL_USE_LIBS Boost)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)
    create_sbl_program(example_ordered_forest_edit_distance)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    file(GLOB TEST_DATA_SET RELATIVE "${DATA_DIR}/" "${DATA_DIR}/*edges.txt*")
    foreach(f ${TEST_DATA_SET})
      foreach(g ${TEST_DATA_SET})
        add_test(example_ordered_forest_edit_distance_${f}_${g} example_ordered_forest_edit_distance.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}" "${CMAKE_CURRENT_SOURCE_DIR}/data/${g}")
      endforeach()
    endforeach()

  endif()
endif()
