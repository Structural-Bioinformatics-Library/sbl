include(${SBL_CMAKE_DIR}/SBL_UseMPFI.cmake)
include(${SBL_CMAKE_DIR}/SBL_UseMPFR.cmake)

message(STATUS "Looking for CGAL library...")

find_package(CGAL COMPONENTS Core REQUIRED)


if(CGAL_FOUND)
  
  message(STATUS "CGAL library found: ${CGAL_DIR}")
  include_directories("${CGAL_DIR}/../../include")
  link_directories("${CGAL_DIR}/..")
  if(SBL_COMMON_LIBS)
    set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} CGAL CGAL_Core)
  else()
    set(SBL_COMMON_LIBS CGAL CGAL_Core)
  endif()
  set(SBL_WITH_CGAL ON)
else()
  message(STATUS "This program requires the CGAL library, and will not be compiled.")
  set(SBL_WITH_CGAL OFF)
endif()
