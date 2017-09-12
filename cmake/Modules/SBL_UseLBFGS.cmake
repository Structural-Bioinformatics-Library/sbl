message(STATUS "Looking for LBFGS++ library...")

find_package(LBFGS)


if(NOT LBFGS_FOUND)

  if(EXISTS $ENV{LBFGS_DIR})
     set(LBFGS_INCLUDE_DIRS $ENV{LBFGS_DIR})
     set(LBFGS_FOUND ON)
    endif()
else()
  set(LBFGS_INCLUDE_DIRS ${LBFGS_INCLUDE_DIR})
endif()


if(LBFGS_FOUND)
  message(STATUS "LBFGS++ library found: ${LBFGS_INCLUDE_DIRS}")
  include_directories(${LBFGS_INCLUDE_DIRS})
else()
  set(SBL_WITH_LBFGS OFF)
endif()
