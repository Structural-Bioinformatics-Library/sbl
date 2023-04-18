set(SBL_USE_LIBS Boost)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})  

  if(SBL_INTEGRATION_TESTS)
    create_sbl_program(example_maximum_clique_finder)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    file(GLOB TEST_DATA_SET RELATIVE "${DATA_DIR}" "${DATA_DIR}/*")
    foreach(f ${TEST_DATA_SET})
      add_test(example_maximum_clique_finder_${f} example_maximum_clique_finder.exe ${DATA_DIR}/${f})
    endforeach()

  endif()
endif()
