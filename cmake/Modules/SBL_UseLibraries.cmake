
if(DEFINED ENV{CMAKE_PREFIX_PATH})
  list(APPEND CMAKE_MODULE_PATH "$ENV{CMAKE_PREFIX_PATH}")
endif()

#Optionals first 
if(SBL_USE_LIBS)
  foreach(comp ${SBL_USE_LIBS})    
    if(EXISTS ${SBL_CMAKE_DIR}/SBL_Use${comp}.cmake)
      include(${SBL_CMAKE_DIR}/SBL_Use${comp}.cmake)
    else()
      message(STATUS "No SBL configuration file for library ${comp}")
    endif()
  endforeach()
endif()

set(SBL_COMMON_LIBS ${SBL_COMMON_LIBS} gmp)
