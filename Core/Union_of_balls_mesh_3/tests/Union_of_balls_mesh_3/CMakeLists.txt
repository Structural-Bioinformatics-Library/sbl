cmake_minimum_required(VERSION 3.12)

set(SBL_USE_LIBS ESBTL CGAL MPFR GMP Boost)
find_package(SBL)
if(SBL_FOUND)

  include(${SBL_USE_FILE})  

  create_sbl_program(test_union_of_balls_mesh_3)
  create_sbl_program(test_union_of_balls_mesh_3_module)
  
  file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*")
  foreach(f ${TEST_DATA_SET})
    add_test(test_union_of_balls_mesh_3_${f} test_union_of_balls_mesh_3.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
  endforeach()

  include(CTest)

endif()
