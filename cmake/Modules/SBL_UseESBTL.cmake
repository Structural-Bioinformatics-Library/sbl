message(STATUS "Looking for ESBTL library...")

  # Third party libraries to be used
  #ESBTL
  file(GLOB ESBTL_PACKAGE RELATIVE "${SBL_DIR}/Third_party_libraries/ESBTL" "${SBL_DIR}/Third_party_libraries/ESBTL/*")
  foreach(dir ${ESBTL_PACKAGE})
  if (EXISTS ${SBL_DIR}/Third_party_libraries/ESBTL/${dir}/include) 

    message(STATUS "ESBTL library found:  ${SBL_DIR}/Third_party_libraries/ESBTL/${dir}")
    include_directories(${SBL_DIR}/Third_party_libraries/ESBTL/${dir}/include)
    set(ESBTL_FOUND ON)
  endif()
  endforeach()
