set(SBL_USE_LIBS CGAL MPFR GMP Boost cifpp)

find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})

  if(SBL_INTEGRATION_TESTS)
    create_sbl_program(example_buried_surface_area_with_labels)
    create_sbl_program(example_buried_surface_area_with_labels_module)
    create_sbl_program(example_buried_surface_area_without_label)
    create_sbl_program(example_buried_surface_area_without_label_module)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    file(GLOB TEST_DATA_SET RELATIVE "${DATA_DIR}" "${DATA_DIR}/*.pdb")
    foreach(f ${TEST_DATA_SET})
      add_test(example_buried_surface_area_with_labels_${f} example_buried_surface_area_with_labels.exe "${DATA_DIR}/${f}")
      add_test(example_buried_surface_area_with_labels_module_${f} example_buried_surface_area_with_labels_module.exe "${DATA_DIR}/${f}")
      add_test(example_buried_surface_area_without_label_${f} example_buried_surface_area_without_label.exe "${DATA_DIR}/${f}")
      add_test(example_buried_surface_area_without_label_module_${f} example_buried_surface_area_without_label_module.exe "${DATA_DIR}/${f}")
    endforeach()

  endif()
endif()
