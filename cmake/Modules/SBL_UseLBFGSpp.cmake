message(STATUS "Looking for LBFGS++ library...")

find_package(LBFGSpp)


if(LBFGSpp_FOUND)
  message(STATUS "LBFGS++ library found: ${LBFGSPP_INCLUDE_DIR}")
  include_directories(${LBFGSPP_INCLUDE_DIR})
else()
  set(SBL_WITH_LBFGSpp OFF)
endif()
