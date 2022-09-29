message(STATUS "Looking for RapidXML library...")
if(NOT RapidXML_FOUND)
  find_path(RAPIDXML_INCLUDE_DIR
    NAMES rapidxml.hpp rapidxml.h
    HINTS ENV RAPIDXML_DIR
    PATH_SUFFIXES include rapidxml
    DOC "The directory containing the RapidXML header files"
    )
endif()


if(NOT RapidXML_FOUND AND RAPIDXML_INCLUDE_DIR)
  if(EXISTS ${RAPIDXML_INCLUDE_DIR}/rapidxml.hpp)
    add_definitions(-DRAPIDXML_EXT_HPP)
    message(STATUS "RapidXML EXTENSION is HPP")
  endif()
  if(EXISTS ${RAPIDXML_INCLUDE_DIR}/rapidxml.h)
    add_definitions(-DRAPIDXML_EXT_H)
    message(STATUS "RapidXML EXTENSION is H")
  endif()
  set(RapidXML_FOUND ON)
    message(STATUS "RapidXML library found : ${RAPIDXML_INCLUDE_DIR}")
    include_directories(${RAPIDXML_INCLUDE_DIR} ${RAPIDXML_INCLUDE_DIR}/..)
else()
  set(SBL_WITH_RAPIDXML OFF)
endif()
