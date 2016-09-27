cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL MPFR GMP Boost)
find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})  
  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(test_alpha_complex_3_VMD_view)
    create_sbl_program(test_fixed_alpha_complex_3_VMD_view)
    create_sbl_program(test_alpha_complex_3_serialize)
    create_sbl_program(test_fixed_alpha_complex_3_serialize)
    
    file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*")
    foreach(f ${TEST_DATA_SET})
      add_test(test_alpha_complex_3_VMD_view_${f} test_alpha_complex_3_VMD_view.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(test_fixed_alpha_complex_3_VMD_view_${f} test_fixed_alpha_complex_3_VMD_view.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(test_alpha_complex_3_serialize_${f} test_alpha_complex_3_serialize.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(test_fixed_alpha_complex_3_serialize_${f} test_fixed_alpha_complex_3_serialize.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
    endforeach()

    include(CTest)
  endif()

endif()
