set(SBL_USE_LIBS CGAL MPFR GMP Boost cifpp)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})

  if(SBL_INTEGRATION_TESTS)
    create_sbl_program(example_protein_representation)

    file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/../data" "${CMAKE_CURRENT_SOURCE_DIR}/../data/*.pdb")
    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    foreach(f ${TEST_DATA_SET})
      add_test(example_protein_representation_${f} example_alignment_engine_sequences.exe "${DATA_DIR}/${f}")
    endforeach()

  endif()
endif()
