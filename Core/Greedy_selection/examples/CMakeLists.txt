set(SBL_USE_LIBS Boost)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if(SBL_INTEGRATION_TESTS)
    create_sbl_program(example_greedy_selection)
    create_sbl_program(example_greedy_selection_incremental)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    file(GLOB EXAMPLE_DATA_SET RELATIVE "${DATA_DIR}" "${DATA_DIR}/*.txt")
    foreach(f ${EXAMPLE_DATA_SET})
      add_test(example_greedy_selection_${f} example_greedy_selection.exe ${DATA_DIR}/${f})
      add_test(example_greedy_selection_incremental_${f} example_greedy_selection_incremental.exe ${DATA_DIR}/${f})
    endforeach()

  endif()
endif()
