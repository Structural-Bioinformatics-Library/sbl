cmake_minimum_required(VERSION 2.6)

find_package(SBL)
set(SBL_USE_LIBS CGAL BLN Ipopt Eigen)

set(CMAKE_EXE_LINKER_FLAGS "-static")

if (SBL_FOUND)

  include( ${SBL_USE_FILE} )

  include_directories($ENV{COINHSL_DIR}/include)
  link_directories($ENV{COINHSL_DIR}/lib)

  
  create_single_source_sbl_application(sbl-transition-graph-generator)
  create_single_source_sbl_application(sbl-el-tg-maker)
  create_single_source_sbl_application(tg2events)

  target_link_libraries(sbl-el-tg-maker.exe pthread)
 
endif()

