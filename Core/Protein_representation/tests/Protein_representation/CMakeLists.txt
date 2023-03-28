set(SBL_USE_LIBS CGAL MPFR GMP Boost cifpp)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})

  create_sbl_program(test_Protein_representation_loader)

  create_sbl_program(test_protein_representation)

  file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*")
  foreach(f ${TEST_DATA_SET})
    add_test(test_protein_representation_${f}  test_protein_representation.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
  endforeach()


  include(CTest)
endif()
