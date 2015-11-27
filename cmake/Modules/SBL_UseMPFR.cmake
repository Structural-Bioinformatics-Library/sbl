message(STATUS "Looking for MPFR library...")

find_package(MPFR)

if(MPFR_FOUND)

  message(STATUS "MPFR library found: ${MPFR_LIBRARIES_DIR}")
  include_directories("${MPFR_INCLUDE_DIR}")
  link_directories("${MPFR_LIBRARIES_DIR}")
  if(BUILD_STATIC_SBL)
    set(MPFR_LINK "${MPFR_LIBRARIES_DIR}/libmpfr.a")
  else()
    set(MPFR_LINK mpfr)
  endif()
  if(SBL_COMMON_LIBS)
    set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} ${MPFR_LINK})
  else()
    set(SBL_COMMON_LIBS ${MPFR_LINK})
  endif()

  set(SBL_WITH_MPFR ON)

else()
  message(STATUS "This program requires the MPFR library, and will not be compiled.")
  set(SBL_WITH_MPFR OFF)
endif()
