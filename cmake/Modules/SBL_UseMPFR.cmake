message(STATUS "Looking for MPFR library...")

if("$ENV{MPFI_DIR}" STREQUAL "")
  if(EXISTS /usr/include/mpfr.h)
     set(MPFR_DIR /usr)
  else()
     set(MPFR_DIR OFF)
  endif()
else()
     set(MPFR_DIR $ENV{MPFR_DIR})
endif()

if(MPFR_DIR)

  message(STATUS "MPFR library found: ${MPFR_DIR}")
  include_directories("${MPFR_DIR}/include")
  link_directories("${MPFR_DIR}/lib")
  set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} mpfr)

  set(SBL_WITH_MPFR ON)

else()
  message(STATUS "This program requires the MPFR library, and will not be compiled.")
  set(SBL_WITH_MPFR OFF)
endif()
