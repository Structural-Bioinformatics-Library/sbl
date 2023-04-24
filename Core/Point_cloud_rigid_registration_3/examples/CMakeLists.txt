set(SBL_USE_LIBS CGAL Eigen MPFR GMP Boost)

find_package(SBL)

if (SBL_FOUND)

  include(${SBL_USE_FILE})

  if (SBL_INTEGRATION_TESTS)
  create_sbl_program(example_point_cloud_rigid_registration_3)
  create_sbl_program(example_point_cloud_rigid_registration_3_transform)
  # create_sbl_program(example_point_cloud_weighted_rigid_registration_3)

  set(DATA_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../data)
  file(GLOB TEST_DATA_SET RELATIVE "${DATA_DIR}" "${DATA_DIR}/points*.txt")

  foreach(f ${TEST_DATA_SET})
    add_test(example_point_cloud_rigid_registration_3_${f} example_point_cloud_rigid_registration_3.exe "${DATA_DIR}/${f}")
  endforeach()

  # foreach(f ${TEST_DATA_SET})
  #   foreach(g ${TEST_DATA_SET})
  #       if (NOT ${f} STREQUAL ${g})
  #         add_test(example_point_cloud_weighted_rigid_registration_3_${f}_${g} example_point_cloud_weighted_rigid_registration_3.exe "${DATA_DIR}/${f}" "${DATA_DIR}/${g}" "${DATA_DIR}/weights.txt")
  #       endif()
  #     endforeach()
  #   endforeach()

  add_test(example_point_cloud_rigid_registration_3_transform example_point_cloud_rigid_registration_3.exe "${DATA_DIR}/points_1.txt" "${DATA_DIR}/points_2.txt" "${DATA_DIR}/points_3.txt")

  endif()
endif()
