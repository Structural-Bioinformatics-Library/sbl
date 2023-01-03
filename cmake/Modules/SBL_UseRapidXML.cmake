

message(STATUS "Looking for RapidXML library...")
set(RAPIDXML_INCLUDE_DIR "$ENV{SBL_DIR}/Third_party_libraries/rapidxml/include/rapidxml")
# set(RAPIDXML_INCLUDE_DIR "${CMAKE_SOURCE_DIR}/Third_party_libraries/rapidxml/include/rapidxml")

# If rapidxml not found before: use the local copy in Third_party_libraries
if(NOT RapidXML_FOUND)
  find_path(${RAPIDXML_INCLUDE_DIR}
    NAMES rapidxml.hpp
    HINTS ENV RAPIDXML_DIR
    PATH_SUFFIXES include rapidxml
    DOC "The directory containing the RapidXML header files"
    )
endif()

# If system files not found: fall back to the local copy
if(NOT RapidXML_FOUND) # AND DEFINED ENV{RAPIDXML_INCLUDE_DIR})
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
