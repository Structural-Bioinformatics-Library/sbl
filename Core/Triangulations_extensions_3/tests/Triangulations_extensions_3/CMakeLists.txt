cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL MPFR GMP Boost)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})  

  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(test_triangulation_extension_3)
    create_sbl_program(test_triangulation_3_serialize)
    create_sbl_program(test_triangulation_3_VMD_view)
    create_sbl_program(test_Delaunay_triangulation_extension_3)
    create_sbl_program(test_regular_triangulation_3_VMD_view)
    
    file(GLOB TEST_DATA_SET_POINTS RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*points.txt")
    foreach(f ${TEST_DATA_SET_POINTS})
      add_test(test_triangulation_extension_3_${f} test_triangulation_extension_3.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(test_triangulation_3_serialize_${f} test_triangulation_3_serialize.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(test_triangulation_3_VMD_view_${f} test_triangulation_3_VMD_view.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(test_Delaunay_triangulation_extension_3_${f} test_Delaunay_triangulation_extension_3.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
    endforeach()
    
    file(GLOB TEST_DATA_SET_SPHERES RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*spheres.txt")
    foreach(f ${TEST_DATA_SET_SPHERES})
      add_test(test_regular_triangulation_3_VMD_view_${f} test_regular_triangulation_3_VMD_view.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
    endforeach()

    include(CTest)


  endif()

endif()
