#This modules tries to find ABSSoftSuite
# Once done this will define
#
#  ABSSS_FOUND - Set to true when ABSSS is found.
#  ABSSS_USE_FILE - CMake file to use ABSSS.
#

#if it is the internal architecture, we add all includes
if(ABSSS_INTERNAL_ARCHITECTURE)
  #add includes of all packages in ABS-core

  # list packages in ABS-core
  file(GLOB ABS_CORE_CONFIGURED_PACKAGES RELATIVE "${ABSSS_DIR}/ABS-core" "${ABSSS_DIR}/ABS-core/*")
	       
  # include ABS-core
  foreach(dir ${ABS_CORE_CONFIGURED_PACKAGES})
  if (EXISTS ${ABSSS_DIR}/ABS-core/${dir}/include) 
    include_directories(${ABSSS_DIR}/ABS-core/${dir}/include)
  endif()
  endforeach()
	       
  # list packages in ABS-models
  file(GLOB ABS_MODELS_CONFIGURED_PACKAGES RELATIVE "${ABSSS_DIR}/ABS-models" "${ABSSS_DIR}/ABS-models/*")
	       
  # include ABS-models
  foreach(dir ${ABS_MODELS_CONFIGURED_PACKAGES})
  if (EXISTS ${ABSSS_DIR}/ABS-models/${dir}/include) 
    include_directories(${ABSSS_DIR}/ABS-models/${dir}/include)
  endif()
  endforeach()


#if not, we just add the main include
else()
  include(${ABSSS_DIR}/include)
endif()
