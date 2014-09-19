message(STATUS "Looking for MPFI library...")

if("$ENV{MPFI_DIR}" STREQUAL "")
  if(EXISTS /usr/include/mpfi.h)
     set(MPFI_DIR /usr)
  else()
     set(MPFI_DIR OFF)
  endif()
else()
     set(MPFI_DIR $ENV{MPFI_DIR})
endif()

if(MPFI_DIR)

  message(STATUS "MPFI library found: ${MPFI_DIR}")
  include_directories("${MPFI_DIR}/include")
  link_directories("${MPFI_DIR}/lib")
  set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} mpfi)

  set(SBL_WITH_MPFI ON)
else()
  message(STATUS "This program requires the MPFI library, and will not be compiled.")
  set(SBL_WITH_MPFI OFF)
endif()
