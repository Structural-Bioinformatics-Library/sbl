message(STATUS "Looking for RapidXML library...")
if(NOT RapidXML_FOUND)
  
  find_path(RAPIDXML_INCLUDE_DIR
    NAMES rapidxml.h
    HINTS ENV RAPIDXML_DIR
    PATH_SUFFIXES include
    DOC "The directory containing the RapidXML header files"
    )
  set(RapidXML_FOUND ON)
endif()


if(RapidXML_FOUND)
    message(STATUS "RapidXML library found : ${RAPIDXML_INCLUDE_DIR}")
  include_directories(${RAPIDXML_INCLUDE_DIR} ${RAPIDXML_INCLUDE_DIR}/..)
else()
  set(SBL_WITH_RAPIDXML OFF)
endif()
