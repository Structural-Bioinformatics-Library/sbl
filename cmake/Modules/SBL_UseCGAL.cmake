message(STATUS "Looking for CGAL library...")

find_package(CGAL COMPONENTS Core REQUIRED)


if(CGAL_FOUND)

  #look for CGAL_INSTALL_PREFIX in CGALConfig.cmake for include and link
  file(STRINGS "${CGAL_DIR}/CGALConfig.cmake" cgal_prefix_line REGEX "CGAL_INSTALL_PREFIX")
  string(REGEX MATCH "CGAL_INSTALL_PREFIX \"(.*)\"" cgal_prefix ${cgal_prefix_line})
  set(CGAL_INSTALL_PREFIX "${CMAKE_MATCH_1}")
  include_directories("${CGAL_INSTALL_PREFIX}/include")
  link_directories("${CGAL_INSTALL_PREFIX}/lib")
  message(STATUS "CGAL library found: ${CGAL_INSTALL_PREFIX}")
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
