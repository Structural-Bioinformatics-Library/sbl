cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS CGAL MPFR GMP Boost)
set(SBL_USE_OPT_LIBS MPFI)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE}) 

  create_sbl_program(test_union_of_balls_surface_volume_3)
  create_sbl_program(test_union_of_balls_surface_volume_3_serialize)
  create_sbl_program(test_union_of_balls_surface_volume_3_module)
  create_sbl_program(test_union_of_balls_surface_volume_3_cavities)
  
  file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*")
  foreach(f ${TEST_DATA_SET})
    add_test(test_union_of_balls_surface_volume_3_${f} test_union_of_balls_surface_volume_3.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
    add_test(test_union_of_balls_surface_volume_3_cavities_${f} test_union_of_balls_surface_volume_3_cavities.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
    add_test(test_union_of_balls_surface_volume_3_serialize_${f} test_union_of_balls_surface_volume_3_serialize.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
    add_test(test_union_of_balls_surface_volume_3_module_${f} test_union_of_balls_surface_volume_3_module.exe -f "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}" -v -l)
  endforeach()

  include(CTest)

endif()
