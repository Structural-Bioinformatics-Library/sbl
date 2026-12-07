set(SBL_USE_LIBS CGAL MPFR GMP Boost cifpp)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})

  if(SBL_INTEGRATION_TESTS)
    create_sbl_program(example_alpha_complex_of_molecular_model)
    create_sbl_program(example_alpha_complex_of_molecular_model_VMD_view)
    create_sbl_program(example_alpha_complex_of_molecular_model_module)
    create_sbl_program(example_alpha_complex_of_molecular_model_with_union_find)
    create_sbl_program(example_unfixed_alpha_complex_of_molecular_model)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    file(GLOB TEST_DATA_SET RELATIVE "${DATA_DIR}" "${DATA_DIR}/*.pdb")
    foreach(f ${TEST_DATA_SET})
      add_test(example_alpha_complex_of_molecular_model_${f} example_alpha_complex_of_molecular_model.exe "${DATA_DIR}/${f}")
      add_test(example_alpha_complex_of_molecular_model_VMD_view_${f} example_alpha_complex_of_molecular_model_VMD_view.exe "${DATA_DIR}/${f}")
      add_test(example_alpha_complex_of_molecular_model_module_${f} example_alpha_complex_of_molecular_model_module.exe "${DATA_DIR}/${f}")
      add_test(example_alpha_complex_of_molecular_model_with_union_find_${f} example_alpha_complex_of_molecular_model_with_union_find.exe "${DATA_DIR}/${f}")
      add_test(example_unfixed_alpha_complex_of_molecular_model_${f} example_unfixed_alpha_complex_of_molecular_model.exe "${DATA_DIR}/${f}")
    endforeach()

  endif()
endif()
