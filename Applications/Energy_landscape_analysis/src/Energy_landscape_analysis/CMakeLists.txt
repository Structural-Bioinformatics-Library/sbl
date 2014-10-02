cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

set(SBL_USE_LIBS CGAL Eigen)
#set(SBL_USE_LIBS CGAL Eigen Ipopt BLN)
find_package(SBL)

if(SBL_FOUND)

  include( ${SBL_USE_FILE} )
#  create_sbl_application(make_graph)
  create_sbl_application(sbl-energy-landscape-analysis)

endif()

