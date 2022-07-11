message(STATUS "Looking for rapidxml library...")

  # Third party libraries to be used
  #rapidxml
  if (EXISTS ${SBL_DIR}/Third_party_libraries/rapidxml/include) 

    message(STATUS "rapidxml library found:  ${SBL_DIR}/Third_party_libraries/rapidxml")
    include_directories(${SBL_DIR}/Third_party_libraries/rapidxml/include)
    add_definitions(-DRAPIDXML_EXT_HPP)
    set(rapidxml_FOUND ON)
  endif()
