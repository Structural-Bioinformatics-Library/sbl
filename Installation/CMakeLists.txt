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

if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/../Documentation/doc) 
  install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/../Documentation/doc DESTINATION .)
endif()

#--------------------------------------------------------------------#
#                            Installing ABS-core                     #
#--------------------------------------------------------------------#



# list packages in ABS-core
file(GLOB ABS_CORE_CONFIGURED_PACKAGES RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/../ABS-core" "${CMAKE_CURRENT_SOURCE_DIR}/../ABS-core/*")
	       
# install ABS-core
foreach(dir ${ABS_CORE_CONFIGURED_PACKAGES})
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/../ABS-core/${dir}/include) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/../ABS-core/${dir}/include DESTINATION ABS-core)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/../ABS-core/${dir}/doc) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/../ABS-core/${dir}/doc DESTINATION .)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/../ABS-core/${dir}/examples) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/../ABS-core/${dir}/examples DESTINATION .)
  endif()
endforeach()

#--------------------------------------------------------------------#
#                            Installing ABS-models                   #
#--------------------------------------------------------------------#

# list packages in ABS-models
file(GLOB ABS_MODELS_CONFIGURED_PACKAGES RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/../ABS-models" "${CMAKE_CURRENT_SOURCE_DIR}/../ABS-models/*")

# install ABS-models
foreach(dir ${ABS_MODELS_CONFIGURED_PACKAGES})
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/../ABS-models/${dir}/include) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/../ABS-models/${dir}/include DESTINATION ABS-models/${dir})
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/../ABS-models/${dir}/doc) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/../ABS-models/${dir}/doc DESTINATION .)
  endif()
endforeach()

#--------------------------------------------------------------------#
#                            Installing ABS-applications             #
#--------------------------------------------------------------------#

# list packages in ABS-applications
file(GLOB ABS_APPLICATIONS_CONFIGURED_PACKAGES RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/../ABS-applications" "${CMAKE_CURRENT_SOURCE_DIR}/../ABS-applications/*")

# install ABS-applications
foreach(dir ${ABS_APPLICATIONS_CONFIGURED_PACKAGES})
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/../ABS-applications/${dir}/include) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/../ABS-applications/${dir}/include DESTINATION ABS-applications/${dir})
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/../ABS-applications/${dir}/sources) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/../ABS-applications/${dir}/sources DESTINATION ABS-applications/${dir})
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/../ABS-applications/${dir}/doc) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/../ABS-applications/${dir}/doc DESTINATION .)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/../ABS-applications/${dir}/plugins) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/../ABS-applications/${dir}/plugins DESTINATION .)
  endif()
endforeach()



include(CPack) 
