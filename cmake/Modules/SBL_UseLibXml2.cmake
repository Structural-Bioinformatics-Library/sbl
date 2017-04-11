message(STATUS "Looking for LibXml2 library...")

find_package(LibXml2)

if(LibXml2_FOUND)
  message(STATUS "LibXml2 library found: ${LIBXML2_INCLUDE_DIR} ${LIBXML2_LIBRARIES}")
  include_directories(${LIBXML2_INCLUDE_DIR})
  link_directories(${LIBXML2_LIBRARIES})
  set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} xml2)
else()
  set(SBL_WITH_LibXml2 OFF)
endif()
