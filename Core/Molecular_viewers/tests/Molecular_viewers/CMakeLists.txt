cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL)
find_package(SBL)

if ( SBL_FOUND )

  include(${SBL_USE_FILE}) 
  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(test_VMD_viewer_sphere_3)
    create_sbl_program(test_PyMOL_viewer_sphere_3)
    create_sbl_program(test_VMD_viewer_point_3)
    create_sbl_program(test_PyMOL_viewer_point_3)

    file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*txt")
    foreach(f ${TEST_DATA_SET})
      add_test(test_VMD_viewer_sphere_3_${f} test_VMD_viewer_sphere_3.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(test_VMD_viewer_point_3_${f} test_VMD_viewer_point_3.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(test_PyMOL_viewer_sphere_3_${f} test_PyMOL_viewer_sphere_3.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
      add_test(test_PyMOL_viewer_point_3_${f} test_PyMOL_viewer_point_3.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
    endforeach()

    include(CTest)
  endif()

else()

endif()
