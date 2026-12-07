
#if it is the internal architecture, we add all includes
if(SBL_INTERNAL_ARCHITECTURE)
	       
  # list packages in Models
  file(GLOB SBL_MODELS_CONFIGURED_PACKAGES RELATIVE "${SBL_DIR}/Models" "${SBL_DIR}/Models/*")
	       
  # include Models
  foreach(dir ${SBL_MODELS_CONFIGURED_PACKAGES})
  if (EXISTS ${SBL_DIR}/Models/${dir}/include) 
    include_directories(${SBL_DIR}/Models/${dir}/include)
  endif()
  endforeach()

endif()