set(SBL_USE_LIBS CGAL MPFR GMP Boost)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_UNIT_TESTS)
    create_sbl_program(test_VMD_viewer_sphere_3)
    create_sbl_program(test_PyMOL_viewer_sphere_3)
    create_sbl_program(test_VMD_viewer_point_3)
    create_sbl_program(test_PyMOL_viewer_point_3)
    create_sbl_program(test_ChimeraX_viewer_sphere_3)
    create_sbl_program(test_ChimeraX_viewer_point_3)

    # These tests build their own data when no file is given.
    add_test(test_PyMOL_viewer_sphere_3 test_PyMOL_viewer_sphere_3.exe)
    add_test(test_ChimeraX_viewer_sphere_3 test_ChimeraX_viewer_sphere_3.exe)
    add_test(test_ChimeraX_viewer_point_3 test_ChimeraX_viewer_point_3.exe)

    set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
    file(GLOB EXAMPLE_DATA_SET RELATIVE "${DATA_DIR}" "${DATA_DIR}/*.txt")
    foreach(f ${TEST_DATA_SET})
      add_test(test_VMD_viewer_sphere_3_${f} test_VMD_viewer_sphere_3.exe "${DATA_DIR}/${f}")
      add_test(test_VMD_viewer_point_3_${f} test_VMD_viewer_point_3.exe "${DATA_DIR}/${f}")
      add_test(test_PyMOL_viewer_sphere_3_${f} test_PyMOL_viewer_sphere_3.exe "${DATA_DIR}/${f}")
      add_test(test_PyMOL_viewer_point_3_${f} test_PyMOL_viewer_point_3.exe "${DATA_DIR}/${f}")
    endforeach()

  endif()
endif()
