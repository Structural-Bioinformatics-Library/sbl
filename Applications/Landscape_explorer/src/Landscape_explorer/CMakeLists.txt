cmake_minimum_required(VERSION 2.6)

find_package(SBL)
set(SBL_USE_LIBS Ipopt CGAL Boost BLN Eigen OpenMP)

if (SBL_FOUND)

  include( ${SBL_USE_FILE} )

  create_sbl_application(sbl-landexp-BH-BLN)
  create_sbl_application(sbl-landexp-TRRT-BLN)
  create_sbl_application(sbl-landexp-hybrid-BH-TRRT-BLN)
  create_sbl_application(sbl-landexp-hybrid-BH-energy-filter-TRRT-BLN)
  #create_sbl_application(sbl-landexp-stratified-TRRT-BLN)
  create_sbl_application(sbl-landexp-TRRT-Himmelbleau)


endif()

