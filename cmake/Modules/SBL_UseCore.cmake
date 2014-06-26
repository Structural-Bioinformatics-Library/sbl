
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

endif()