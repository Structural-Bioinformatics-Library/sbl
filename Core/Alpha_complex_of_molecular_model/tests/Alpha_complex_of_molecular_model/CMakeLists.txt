cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP  Boost)
find_package(SBL)

if ( SBL_FOUND )

  include(${SBL_USE_FILE}) 
  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(test_alpha_complex_of_molecular_model)
    create_sbl_program(test_alpha_complex_of_molecular_model_VMD_view)
    create_sbl_program(test_alpha_complex_of_molecular_model_module)
    create_sbl_program(test_alpha_complex_of_molecular_model_with_union_find)
    create_sbl_program(test_unfixed_alpha_complex_of_molecular_model)

    file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*")
    foreach(f ${TEST_DATA_SET})
      add_test(test_alpha_complex_of_molecular_model_${f} test_alpha_complex_of_molecular_model.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(test_alpha_complex_of_molecular_model_VMD_view_${f} test_alpha_complex_of_molecular_model_VMD_view.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(test_alpha_complex_of_molecular_model_module_${f} test_alpha_complex_of_molecular_model_module.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(test_alpha_complex_of_molecular_model_with_union_find_${f} test_alpha_complex_of_molecular_model_with_union_find.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(test_unfixed_alpha_complex_of_molecular_model_${f} test_unfixed_alpha_complex_of_molecular_model.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}" 10.)
    endforeach()

    include(CTest)
  endif()

endif()
