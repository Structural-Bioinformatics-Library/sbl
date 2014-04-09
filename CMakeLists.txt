project(ABSSoftSuite)

cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

set(CMAKE_INSTALL_PREFIX ".")

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )
endif()

#--------------------------------------------------------------------#
#                            Installing Documentation                #
#--------------------------------------------------------------------#

if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Documentation/doc) 
  install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Documentation/doc DESTINATION .)
endif()

#--------------------------------------------------------------------#
#                            Installing ABS-core                     #
#--------------------------------------------------------------------#



# list packages in ABS-core
file(GLOB ABS_CORE_CONFIGURED_PACKAGES RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/ABS-core" "${CMAKE_CURRENT_SOURCE_DIR}/ABS-core/*")
	       
# install ABS-core
foreach(dir ${ABS_CORE_CONFIGURED_PACKAGES})
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/ABS-core/${dir}/include) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/ABS-core/${dir}/include DESTINATION .)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/ABS-core/${dir}/doc) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/ABS-core/${dir}/doc DESTINATION .)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/ABS-core/${dir}/doc/${dir}/fig) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/ABS-core/${dir}/doc/${dir}/fig DESTINATION doc)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/ABS-core/${dir}/examples) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/ABS-core/${dir}/examples DESTINATION .)
  endif() 
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/ABS-core/${dir}/tests) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/ABS-core/${dir}/tests DESTINATION .)
  endif()
endforeach()

#--------------------------------------------------------------------#
#                            Installing ABS-models                   #
#--------------------------------------------------------------------#

# list packages in ABS-models
file(GLOB ABS_MODELS_CONFIGURED_PACKAGES RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/ABS-models" "${CMAKE_CURRENT_SOURCE_DIR}/ABS-models/*")

# install ABS-models
foreach(dir ${ABS_MODELS_CONFIGURED_PACKAGES})
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/ABS-models/${dir}/include) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/ABS-models/${dir}/include DESTINATION .)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/ABS-models/${dir}/doc) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/ABS-models/${dir}/doc DESTINATION .)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/ABS-models/${dir}/doc/${dir}/fig) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/ABS-models/${dir}/doc/${dir}/fig DESTINATION doc)
  endif()
endforeach()

#--------------------------------------------------------------------#
#                            Installing ABS-applications             #
#--------------------------------------------------------------------#

# list packages in ABS-applications
file(GLOB ABS_APPLICATIONS_CONFIGURED_PACKAGES RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/ABS-applications" "${CMAKE_CURRENT_SOURCE_DIR}/ABS-applications/*")

# install ABS-applications
foreach(dir ${ABS_APPLICATIONS_CONFIGURED_PACKAGES})
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/ABS-applications/${dir}/src) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/ABS-applications/${dir}/src DESTINATION applications/${dir})
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/ABS-applications/${dir}/demos) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/ABS-applications/${dir}/demos DESTINATION applications/${dir})
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/ABS-applications/${dir}/demos/results) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/ABS-applications/${dir}/demos/results DESTINATION doc/${dir})
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/ABS-applications/${dir}/demos/data) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/ABS-applications/${dir}/demos/data DESTINATION doc/${dir})
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/ABS-applications/${dir}/doc) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/ABS-applications/${dir}/doc DESTINATION .)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/ABS-applications/${dir}/doc/${dir}/fig) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/ABS-applications/${dir}/doc/${dir}/fig DESTINATION doc)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/ABS-applications/${dir}/plugins) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/ABS-applications/${dir}/plugins DESTINATION applications/${dir})
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/ABS-applications/${dir}/python) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/ABS-applications/${dir}/python DESTINATION applications/${dir})
  endif()
endforeach()

#--------------------------------------------------------------------#
#                            Installing Third party libraries        #
#--------------------------------------------------------------------#

#get last version of ESBTL
file(GLOB ESBTL_VERSIONS_DIRECTORIES "${CMAKE_CURRENT_SOURCE_DIR}/Third_party_libraries/ESBTL/*")

install(DIRECTORY ${ESBTL_VERSIONS_DIRECTORIES}/include DESTINATION .)


#--------------------------------------------------------------------#
#                            Installing CMakeLists                   #
#--------------------------------------------------------------------#

install(FILES ${CMAKE_CURRENT_SOURCE_DIR}/cmake/modules/ABSSSConfig.cmake DESTINATION .)

install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/cmake DESTINATION .)

install(FILES ${CMAKE_CURRENT_SOURCE_DIR}/Installation/CMakeLists.txt DESTINATION .)


#-----------------------------------------------------------------------#
#                            Generation of tar.gz and zip for the moment#
#-----------------------------------------------------------------------#

include(InstallRequiredSystemLibraries)

set(CPACK_GENERATOR "TGZ" "ZIP")

include(CPack) 


