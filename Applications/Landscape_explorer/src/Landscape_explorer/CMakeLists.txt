cmake_minimum_required(VERSION 2.6)

find_package(SBL)
set(SBL_USE_LIBS Ipopt CGAL Boost BLN Eigen)

if (SBL_FOUND)

  include( ${SBL_USE_FILE} )

  create_sbl_application(test-BLN)
  create_sbl_application(test-example)

endif()

