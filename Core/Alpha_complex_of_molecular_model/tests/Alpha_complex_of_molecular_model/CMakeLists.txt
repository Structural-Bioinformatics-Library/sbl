cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP  Boost)
find_package(SBL)

if ( SBL_FOUND )

  include(${SBL_USE_FILE}) 
  create_sbl_program(test_alpha_complex_of_molecular_model)
  create_sbl_program(test_alpha_complex_of_molecular_model_VMD_draw)
  create_sbl_program(test_alpha_complex_of_molecular_model_module)
  create_sbl_program(test_fixed_alpha_complex_of_molecular_model)
  create_sbl_program(test_fixed_alpha_complex_of_molecular_model_VMD_draw)
  create_sbl_program(test_fixed_alpha_complex_of_molecular_model_module)

  file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*")
  foreach(f ${TEST_DATA_SET})
      add_test(test_alpha_complex_of_molecular_model_${f} test_alpha_complex_of_molecular_model.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(test_alpha_complex_of_molecular_model_VMD_draw_${f} test_alpha_complex_of_molecular_model_VMD_draw.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(test_alpha_complex_of_molecular_model_module_${f} test_alpha_complex_of_molecular_model_module.exe -f "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}" -v -o -l)
      add_test(test_fixed_alpha_complex_of_molecular_model_${f} test_alpha_complex_of_molecular_model.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(test_fixed_alpha_complex_of_molecular_model_VMD_draw_${f} test_alpha_complex_of_molecular_model_VMD_draw.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(test_fixed_alpha_complex_of_molecular_model_module_${f} test_alpha_complex_of_molecular_model_module.exe -f "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}" -v -o -l)
  endforeach()

  include(CTest)

endif()
