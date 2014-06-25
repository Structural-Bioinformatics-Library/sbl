#This modules tries to find SBL
# Once done this will define
#
#  SBL_FOUND - Set to true when SBL is found.
#  SBL_USE_FILE - CMake file to use SBL.
# 
 
if(SBL_USE_LIBS)
  foreach(comp ${SBL_USE_LIBS})
    if(EXISTS ${SBL_CMAKE_DIR}/UseSBLWith${comp}.cmake)
      include(${SBL_CMAKE_DIR}/UseSBLWith${comp}.cmake)
    else()
      message(STATUS "No SBL configuration file for library ${comp}")
    endif()
  endforeach()
endif()

include(${SBL_CMAKE_DIR}/UseSBLWithBoost.cmake)
include(${SBL_CMAKE_DIR}/UseSBLWithESBTL.cmake)

include(${SBL_CMAKE_DIR}/SBL_CreateSingleSourceSBLProgram.cmake)


#if it is the internal architecture, we add all includes
if(SBL_INTERNAL_ARCHITECTURE)
  #add includes of all packages in Core

  # list packages in Core
  file(GLOB SBL_CORE_CONFIGURED_PACKAGES RELATIVE "${SBL_DIR}/Core" "${SBL_DIR}/Core/*")
	       
  # include Core
  foreach(dir ${SBL_CORE_CONFIGURED_PACKAGES})
  if (EXISTS ${SBL_DIR}/Core/${dir}/include) 
    include_directories(${SBL_DIR}/Core/${dir}/include)
  endif()
  endforeach()
	       
  # list packages in Models
  file(GLOB SBL_MODELS_CONFIGURED_PACKAGES RELATIVE "${SBL_DIR}/Models" "${SBL_DIR}/Models/*")
	       
  # include Models
  foreach(dir ${SBL_MODELS_CONFIGURED_PACKAGES})
  if (EXISTS ${SBL_DIR}/Models/${dir}/include) 
    include_directories(${SBL_DIR}/Models/${dir}/include)
  endif()
  endforeach()

endif()