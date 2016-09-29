cmake_minimum_required(VERSION 2.6)

set(SBL_USE_LIBS CGAL Eigen MPFR GMP Boost)
find_package(SBL)

if(SBL_FOUND)

  include(${SBL_USE_FILE})  
  if(NOT SBL_INCOMPLETE_DEPENDENCIES)
    create_sbl_program(test_point_cloud_rigid_registration_3)

    file(GLOB TEST_DATA_SET RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/data" "${CMAKE_CURRENT_SOURCE_DIR}/data/*txt")
    foreach(f ${TEST_DATA_SET})
      add_test(test_point_cloud_rigid_registration_3_${f} test_point_cloud_rigid_registration_3.exe "${CMAKE_CURRENT_SOURCE_DIR}/data/${f}")
    endforeach()

    include(CTest)
  endif()

else()

  message(STATUS "This program requires the SBL, and will not be compiled.")

endif()
