message(STATUS "Looking for CGAL library...")

find_package(CGAL COMPONENTS Core)

if(CGAL_FOUND)

  # Since CGAL 5.0, CGAL is header-only (https://doc.cgal.org/latest/Manual/installation.html):
  # only its include directory is needed. GMP and MPFR are linked through SBL_USE_LIBS.
  # CGAL_VERSION is set by find_package(CGAL) from CGALConfigVersion.cmake.
  if(NOT DEFINED CGAL_VERSION)
    message(WARNING "CGAL version unknown: assuming CGAL >= 5.0")
  elseif(CGAL_VERSION VERSION_LESS 5.0)
    message(FATAL_ERROR "CGAL >= 5.0 is required (found ${CGAL_VERSION})")
  endif()

  message(STATUS "CGAL ${CGAL_VERSION} found: ${CGAL_INCLUDE_DIRS}")
  include_directories(${CGAL_INCLUDE_DIRS})

else()
  set(SBL_WITH_CGAL OFF)
endif()
