cmake_minimum_required(VERSION 2.6)

find_package(SBL)
set(SBL_USE_LIBS CGAL BLN Ipopt Eigen)

if (SBL_FOUND)

  include( ${SBL_USE_FILE} )

  include_directories($ENV{COINHSL_DIR}/include)
  link_directories($ENV{COINHSL_DIR}/lib)
  
  create_single_source_sbl_application(sbl-transition-graph-generator)
  create_single_source_sbl_application(sbl-el-tg-maker)
  create_single_source_sbl_application(tg2events)

endif()

