message(STATUS "Looking for RapidXML library...")
if(NOT RapidXML_FOUND)
  set(RAPIDXML_INCLUDE_DIR OFF)
  find_path(RAPIDXML_INCLUDE_DIR
    NAMES rapidxml.hpp
    HINTS ENV RAPIDXML_DIR
    PATH_SUFFIXES include rapidxml
    DOC "The directory containing the RapidXML header files"
    )
endif()


if(NOT RapidXML_FOUND AND RAPIDXML_INCLUDE_DIR)
  add_definitions(-DRAPIDXML_EXT_HPP)
  message(STATUS "RapidXML EXTENSION is HPP")
  set(RapidXML_FOUND ON)
endif()

if(NOT RapidXML_FOUND AND NOT RAPIDXML_INCLUDE_DIR)
  set(RAPIDXML_INCLUDE_DIR OFF)
  find_path(RAPIDXML_INCLUDE_DIR
    NAMES rapidxml.h
    HINTS ENV RAPIDXML_DIR
    PATH_SUFFIXES include rapidxml
    DOC "The directory containing the RapidXML header files"
    )
endif()

if(NOT RapidXML_FOUND AND RAPIDXML_INCLUDE_DIR)
  add_definitions(-DRAPIDXML_EXT_H)
  message(STATUS "RapidXML EXTENSION is H")
  set(RapidXML_FOUND ON)
endif()

if(RapidXML_FOUND)
    message(STATUS "RapidXML library found : ${RAPIDXML_INCLUDE_DIR}")
    include_directories(${RAPIDXML_INCLUDE_DIR} ${RAPIDXML_INCLUDE_DIR}/..)
else()
  set(SBL_WITH_RAPIDXML OFF)
endif()
