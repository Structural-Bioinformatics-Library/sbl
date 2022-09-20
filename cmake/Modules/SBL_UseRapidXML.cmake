message(STATUS "Looking for RapidXML library...")

  # Third party libraries to be used
  #RapidXML
  if (EXISTS ${SBL_DIR}/Third_party_libraries/rapidxml/include) 

    message(STATUS "RapidXML library found:  ${SBL_DIR}/Third_party_libraries/rapidxml")
    include_directories(${SBL_DIR}/Third_party_libraries/rapidxml/include)
    add_definitions(-DRAPIDXML_EXT_HPP)
    set(RapidXML_FOUND ON)
  endif()
