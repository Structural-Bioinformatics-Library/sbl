message(STATUS "Looking for cifpp library...")

find_package(cifpp)

if(cifpp_FOUND)
  # Libraries provided by libcifpp
  set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} cifpp::cifpp) #distribution
  message(STATUS "cifpp library found")
  add_definitions("-DSBL_WITH_cifpp")
else()
  message(STATUS "cifpp library not found")
  set(SBL_WITH_cifpp OFF)
endif()
