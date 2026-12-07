set(SBL_USE_LIBS CGAL MPFR GMP Boost cifpp)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})

  if(SBL_INTEGRATION_TESTS)
    create_sbl_program(example_apurva)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    add_test(example_apurva example_apurva.exe "${DATA_DIR}/1vfb.pdb" "${DATA_DIR}/2iff.cif.gz")

  endif()
endif()
