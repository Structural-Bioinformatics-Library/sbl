message(STATUS "Looking for cifpp library...")

find_package(FastFloat QUIET CONFIG) # dependency of cifpp 9.0.*
find_package(fmt CONFIG REQUIRED)

find_package(cifpp CONFIG)

if(cifpp_FOUND)
  # Libraries provided by libcifpp
  set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} cifpp::cifpp fmt::fmt) #distribution
  message(STATUS "cifpp library found")
  add_definitions("-DSBL_WITH_cifpp")
else()
  message(STATUS "cifpp library not found")
  set(SBL_WITH_cifpp OFF)
endif()
