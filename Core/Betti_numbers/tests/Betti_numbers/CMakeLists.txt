cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL MPFR GMP Boost)
find_package(SBL)

if ( SBL_FOUND )

  include(${SBL_USE_FILE}) 
  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(test_Betti_numbers_1)
    create_sbl_program(test_Betti_numbers_2_from_weighted_points)
    create_sbl_program(test_Betti_numbers_2_from_alpha_complex)

    add_test(test_Betti_numbers_1 test_Betti_numbers_1.exe)
    file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*")
    foreach(f ${TEST_DATA_SET})
      add_test(test_Betti_numbers_2_from_weighted_points_${f} test_Betti_numbers_2_from_weighted_points.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(test_Betti_numbers_2_from_alpha_complex_${f} test_Betti_numbers_2_from_alpha_complex.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
    endforeach()

    include(CTest)
  endif()


endif()
