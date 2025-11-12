

message(STATUS "Looking for RapidXML library...")

# Try to locate rapidxml.hpp or rapidxml.h
if(NOT RapidXML_FOUND)

  find_path(RAPIDXML_INCLUDE_DIR
    NAMES rapidxml.hpp rapidxml.h
    DOC "The directory containing the RapidXML header files"
    )

  if(EXISTS ${RAPIDXML_INCLUDE_DIR}/rapidxml.hpp)
    add_definitions(-DRAPIDXML_EXT_HPP)
    message(STATUS "RapidXML EXTENSION is HPP")
    message(STATUS "RapidXML library found : ${RAPIDXML_INCLUDE_DIR}")
    include_directories(${RAPIDXML_INCLUDE_DIR} ${RAPIDXML_INCLUDE_DIR}/..)
    set(RapidXML_FOUND ON)
  elseif(EXISTS ${RAPIDXML_INCLUDE_DIR}/rapidxml.h)
	  add_definitions(-DRAPIDXML_EXT_H)
	  message(STATUS "RapidXML EXTENSION is H from directory ${RAPIDXML_INCLUDE_DIR}")
	  message(STATUS "RapidXML library found : ${RAPIDXML_INCLUDE_DIR}")
	  include_directories(${RAPIDXML_INCLUDE_DIR} ${RAPIDXML_INCLUDE_DIR}/..)
	  set(RapidXML_FOUND ON)
  else()
    message(STATUS "RapidXML not found")
    set(SBL_WITH_RAPIDXML OFF)
  endif()

endif()
