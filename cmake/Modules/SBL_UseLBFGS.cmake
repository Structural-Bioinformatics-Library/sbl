message(STATUS "Looking for LBFGS++ library...")

find_package(LBFGS)

if(LBFGS_FOUND)
  message(STATUS "LBFGS++ library found: ${LBFGS_INCLUDE_DIR}")
  include_directories(${LBFGS_INCLUDE_DIR})
else()
  set(SBL_WITH_LBFGS OFF)
endif()
