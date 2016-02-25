cmake_minimum_required(VERSION 2.6)

find_package(SBL)
set(SBL_USE_LIBS CGAL BLN Ipopt Boost Eigen)

if (SBL_FOUND)

  include( ${SBL_USE_FILE} )

  create_sbl_application(assesment-landscape-explorer-BLN)
  create_sbl_application(convert-bin2txt)
  create_sbl_application(trrt-BLN)
  create_sbl_application(stratified-trrt-BLN)
  create_sbl_application(basin-hopping-BLN)
  create_sbl_application(hybrid-TRRT-BH-BLN)
  create_sbl_application(generate-energy-neighborhood-profiles)
  create_sbl_application(generate-random-points)
  create_sbl_application(compare-acceptance-tests)

endif()

