project(SBL)

cmake_minimum_required(VERSION 2.4.5)

set(CMAKE_ALLOW_LOOSE_LOOP_CONSTRUCTS true)

set(CMAKE_INSTALL_PREFIX ".")

if ( COMMAND cmake_policy )
  cmake_policy( SET CMP0003 NEW )
endif()

#--------------------------------------------------------------------#
#                            Installing Documentation                #
#--------------------------------------------------------------------#

if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/documentation/doc) 
  install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/documentation/doc DESTINATION .)
endif()

#--------------------------------------------------------------------#
#                            Installing Core                     #
#--------------------------------------------------------------------#



# list packages in Core
file(GLOB SBL_CORE_CONFIGURED_PACKAGES RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/Core" "${CMAKE_CURRENT_SOURCE_DIR}/Core/*")
	       
# install Core
foreach(dir ${SBL_CORE_CONFIGURED_PACKAGES})
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/include) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/include DESTINATION .)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/src) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/src DESTINATION applications/${dir})
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/doc) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/doc DESTINATION .)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/doc/${dir}/fig) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/doc/${dir}/fig DESTINATION doc)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/examples) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/examples DESTINATION .)
  endif() 
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/tests) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/tests DESTINATION .)
  endif()
endforeach()

#--------------------------------------------------------------------#
#                            Installing Models                   #
#--------------------------------------------------------------------#

# list packages in Models
file(GLOB SBL_MODELS_CONFIGURED_PACKAGES RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/Models" "${CMAKE_CURRENT_SOURCE_DIR}/Models/*")

# install Models
foreach(dir ${SBL_MODELS_CONFIGURED_PACKAGES})
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Models/${dir}/include) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Models/${dir}/include DESTINATION .)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Models/${dir}/doc) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Models/${dir}/doc DESTINATION .)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Models/${dir}/doc/${dir}/fig) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Models/${dir}/doc/${dir}/fig DESTINATION doc)
  endif()
endforeach()

#--------------------------------------------------------------------#
#                            Installing Applications             #
#--------------------------------------------------------------------#

# list packages in Applications
file(GLOB SBL_APPLICATIONS_CONFIGURED_PACKAGES RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/Applications" "${CMAKE_CURRENT_SOURCE_DIR}/Applications/*")

# install Applications
foreach(dir ${SBL_APPLICATIONS_CONFIGURED_PACKAGES})
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/src) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/src DESTINATION applications/${dir})
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/demos) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/demos DESTINATION applications/${dir})
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/demos/results) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/demos/results DESTINATION doc/${dir})
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/demos/data) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/demos/data DESTINATION doc/${dir})
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/doc) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/doc DESTINATION .)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/doc/${dir}/fig) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/doc/${dir}/fig DESTINATION doc)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/plugins) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/plugins DESTINATION applications/${dir})
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/python) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/python DESTINATION applications/${dir})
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

install(FILES ${CMAKE_CURRENT_SOURCE_DIR}/cmake/modules/SBLConfig.cmake DESTINATION .)

install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/cmake DESTINATION .)

install(FILES ${CMAKE_CURRENT_SOURCE_DIR}/installation/CMakeLists.txt DESTINATION .)


#-----------------------------------------------------------------------#
#                            Generation of tar.gz and zip for the moment#
#-----------------------------------------------------------------------#

include(InstallRequiredSystemLibraries)

set(CPACK_GENERATOR "TGZ" "ZIP")

include(CPack) 


