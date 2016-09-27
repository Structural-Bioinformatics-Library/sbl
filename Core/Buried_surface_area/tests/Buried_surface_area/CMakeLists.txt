cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS ESBTL CGAL MPFI MPFR GMP Boost)
find_package(SBL)

if ( SBL_FOUND )

  include(${SBL_USE_FILE}) 
  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(test_buried_surface_area_with_labels)
    create_sbl_program(test_buried_surface_area_with_labels_module)
    create_sbl_program(test_buried_surface_area_without_label)
    create_sbl_program(test_buried_surface_area_without_label_module)

    file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*")
    foreach(f ${TEST_DATA_SET})
      add_test(test_buried_surface_area_with_labels_${f} test_buried_surface_area_with_labels.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(test_buried_surface_area_with_labels_module_${f} test_buried_surface_area_with_labels_module.exe ${CMAKE_CURRENT_SOURCE_DIR}/data/${f})
      add_test(test_buried_surface_area_without_label_${f} test_buried_surface_area_without_label.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(test_buried_surface_area_without_label_module_${f} test_buried_surface_area_without_label_module.exe ${CMAKE_CURRENT_SOURCE_DIR}/data/${f})
    endforeach()

    include(CTest)
  endif()

endif()
