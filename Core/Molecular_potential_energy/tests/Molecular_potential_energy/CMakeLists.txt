cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost)
if(SBL_FOUND)

  include(${SBL_USE_FILE})  

  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(test_molecular_potential_energy)

    file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*")
    foreach(f ${TEST_DATA_SET})
      add_test(test_molecular_potential_energy_${f}  test_molecular_potential_energy.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
    endforeach()

    include(CTest)
  endif()

endif()
