#This modules tries to find ABSSoftSuite
# Once done this will define
#
#  ABSSS_FOUND - Set to true when ABSSS is found.
#  ABSSS_USE_FILE - CMake file to use ABSSS.
#

#if it is the internal architecture, we add all includes
if(ABSSS_INTERNAL_ARCHITECTURE)
  #add includes of all packages in ABS-core

  # list packages in ABS-experimental
  file(GLOB ABS_EXPERIMENTAL_CONFIGURED_PACKAGES RELATIVE "${ABSSS_DIR}/Under_development" "${ABSSS_DIR}/Under_development/*")
	       
  # include ABS-experimental
  foreach(dir ${ABS_EXPERIMENTAL_CONFIGURED_PACKAGES})
  if (EXISTS ${ABSSS_DIR}/Under_development/${dir}/include) 
    include_directories(${ABSSS_DIR}/Under_development/${dir}/include)
  endif()
  endforeach()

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

  # Third party libraries to be used
  file(GLOB ESBTL_PACKAGE RELATIVE "${ABSSS_DIR}/Third_party_libraries/ESBTL" "${ABSSS_DIR}/Third_party_libraries/ESBTL/*")
  foreach(dir ${ESBTL_PACKAGE})
  if (EXISTS ${ABSSS_DIR}/Third_party_libraries/ESBTL/${dir}/include) 
    include_directories(${ABSSS_DIR}/Third_party_libraries/ESBTL/${dir}/include)
  endif()
  endforeach()

#if not, two cases: ABSSS is installed or not
else()
  if(EXISTS ${ABSSS_DIR}/cmake/modules/UseABSSS.cmake)
    include_directories(${ABSSS_DIR}/include)
  else()
   if(EXISTS $ENV{ABSSS_DIR})
    include_directories($ENV{ABSSS_DIR}/include)
   endif()
  endif()
endif()

message("${ABSSS_DIR}")
