cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL MPFR GMP Boost)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})  

  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(test_cell_complex_shelling_diagram_for_triangulation_2_build)
    create_sbl_program(test_cell_complex_shelling_diagram_for_triangulation_2_copy)
    create_sbl_program(test_cell_complex_shelling_diagram_for_triangulation_2_serialize)
    
    file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*")
    foreach(f ${TEST_DATA_SET})
      add_test(test_cell_complex_shelling_diagram_for_triangulation_2_build_${f} test_cell_complex_shelling_diagram_for_triangulation_2_build.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(test_cell_complex_shelling_diagram_for_triangulation_2_copy_${f} test_cell_complex_shelling_diagram_for_triangulation_2_copy.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(test_cell_complex_shelling_diagram_for_triangulation_2_serialize_${f} test_cell_complex_shelling_diagram_for_triangulation_2_serialize.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
    endforeach()

    include(CTest)
  endif()

endif()
