message(STATUS "Looking for MPFI library...")

find_package(MPFI)

if(MPFI_FOUND)

  message(STATUS "MPFI library found: ${MPFI_LIBRARIES_DIR}")
  include_directories("${MPFI_INCLUDE_DIR}")
  link_directories("${MPFI_LIBRARIES_DIR}")
  if(SBL_COMMON_LIBS)
    set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} mpfi)
  else()
    set(SBL_COMMON_LIBS mpfi)
  endif()

  set(SBL_WITH_MPFI ON)
  add_definitions(-DSBL_WITH_MPFI)
else()
  message(STATUS "This program requires the MPFI library, and will not be compiled.")
  set(SBL_WITH_MPFI OFF)
endif()
