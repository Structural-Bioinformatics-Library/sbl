cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )  
endif()

set(LP_SOLVE_DIR $ENV{LP_SOLVE_DIR})
if(LP_SOLVE_DIR)
else()
    message(FATAL_ERROR "LP_SOLVE_DIR does not exist, please define this environment variable to the root dir of the lp-solve package.")
endif()

set(SBL_USE_LIBS CGAL Eigen)
find_package(SBL)

if(SBL_FOUND)

  
  include( ${SBL_USE_FILE} )
  set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} boost_regex boost_timer boost_filesystem)
  create_sbl_application(sbl-energy-landscape-comparison)

endif()

