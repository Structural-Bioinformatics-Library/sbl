message(STATUS "Looking for GMP library...")

find_package(GMP)

if(GMP_FOUND)

  message(STATUS "GMP library found: ${GMP_LIBRARIES_DIR}")
  include_directories("${GMP_INCLUDE_DIR}")
  link_directories("${GMP_LIBRARIES_DIR}")
  if(SBL_COMMON_LIBS)
    set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} gmp)
  else()
    set(SBL_COMMON_LIBS gmp)
  endif()

  set(SBL_WITH_GMP ON)
else()
  message(STATUS "This program requires the GMP library, and will not be compiled.")
  set(SBL_WITH_GMP OFF)
endif()
