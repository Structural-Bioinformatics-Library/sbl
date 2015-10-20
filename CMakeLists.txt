project(sbl)

cmake_minimum_required(VERSION 2.6)

#--------------------------------------------------------------------#
#                            Installing Documentation                #
#--------------------------------------------------------------------#

if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/doc) 
  install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/doc DESTINATION share)
endif()

#--------------------------------------------------------------------#
#                            Installing Core                         #
#--------------------------------------------------------------------#



# list packages in Core
file(GLOB SBL_CORE_CONFIGURED_PACKAGES RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/Core" "${CMAKE_CURRENT_SOURCE_DIR}/Core/*")
	       
# install Core
foreach(dir ${SBL_CORE_CONFIGURED_PACKAGES})
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/include) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/include DESTINATION .)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/src) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/src DESTINATION share/doc/SBL)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/doc) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/doc DESTINATION share)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/doc/SBL/${dir}/fig) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/doc/SBL/${dir}/fig DESTINATION share/doc/SBL)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/examples) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/examples DESTINATION share/doc/SBL)
  endif() 
#  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/tests) 
#    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/tests DESTINATION .)
#  endif()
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
#    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Models/${dir}/include DESTINATION share/doc/SBL/examples)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Models/${dir}/doc) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Models/${dir}/doc DESTINATION share)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Models/${dir}/doc/SBL/${dir}/fig) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Models/${dir}/doc/SBL/${dir}/fig DESTINATION share/doc/SBL)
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
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/src DESTINATION share/doc/SBL)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/demos) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/demos DESTINATION share/doc/SBL)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/doc) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/doc DESTINATION share)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/doc/SBL/${dir}/fig) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/doc/SBL/${dir}/fig DESTINATION share/doc/SBL)
  endif()
#  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/plugins) 
#    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/plugins DESTINATION applications/${dir})
#  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/python) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/python DESTINATION lib)
  endif()
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/python) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/python DESTINATION lib)
  endif()

  file(GLOB SBL_PYTHON_SCRIPTS RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/scripts" "${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/scripts/*py")
    foreach(f ${SBL_PYTHON_SCRIPTS})
      install(FILES ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/scripts/${f} DESTINATION bin)
    endforeach()
endforeach()

#--------------------------------------------------------------------#
#                            Installing Third party libraries        #
#--------------------------------------------------------------------#

#get last version of ESBTL
file(GLOB ESBTL_VERSIONS_DIRECTORIES "${CMAKE_CURRENT_SOURCE_DIR}/Third_party_libraries/ESBTL/*")

install(DIRECTORY ${ESBTL_VERSIONS_DIRECTORIES}/include DESTINATION .)

#--------------------------------------------------------------------#
#                            Installing VMD Plugins                  #
#--------------------------------------------------------------------#

if ( SBL_VMD_PLUGINS ) 

# list VMD plugins
file(GLOB VMD_PLUGINS_ARCHIVE "${CMAKE_CURRENT_SOURCE_DIR}/scripts/vmd/*tgz")
foreach(dir ${SBL_APPLICATIONS_CONFIGURED_PACKAGES})
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/plugins/vmd) 
    file(GLOB vmd_application_plugins "${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/plugins/vmd/*tgz")
    foreach(plugin "${vmd_application_plugins}")
      list(APPEND VMD_PLUGINS_ARCHIVE ${plugin})
    endforeach()
  endif()
endforeach()

foreach(plugin ${VMD_PLUGINS_ARCHIVE})

    #untar the archived plugin
    execute_process(COMMAND "tar" "-xzf" "${plugin}")

    string(REGEX MATCHALL "[^/]+" plugin_regex ${plugin})

    list(LENGTH plugin_regex num)
    list(GET plugin_regex -1 plugin_archive)

    string(REPLACE ".tgz" "" plugin_name ${plugin_archive})
    file(GLOB plugin_dir RELATIVE "${CMAKE_CURRENT_BINARY_DIR}" "${CMAKE_CURRENT_BINARY_DIR}/${plugin_name}*")

    #move the plugins in VMD directory
    if(NOT EXISTS "${SBL_VMD_PLUGINS}/lib/vmd/plugins/noarch/tcl/${plugin_dir}")
      message(STATUS "Installing VMD plugin ${plugin_name}...")
      execute_process(COMMAND "cp"  "-r" "${CMAKE_CURRENT_BINARY_DIR}/${plugin_dir}" "${SBL_VMD_PLUGINS}/lib/vmd/plugins/noarch/tcl")
      file(STRINGS "${CMAKE_CURRENT_BINARY_DIR}/${plugin_dir}/pkgIndex.tcl" vmd_install_extension_comment LIMIT_COUNT "1")
      string(REPLACE "#" "" vmd_install_extension ${vmd_install_extension_comment})
      file(APPEND "${SBL_VMD_PLUGINS}/lib/vmd/.vmdrc" "${vmd_install_extension}\n")
      
    endif()

endforeach()

include(CTest) 

endif()


#--------------------------------------------------------------------#
#                            Installing CMake                        #
#--------------------------------------------------------------------#

install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/cmake DESTINATION share)

#-----------------------------------------------------------------------#
#                            Generation of tar.gz and zip for the moment#
#-----------------------------------------------------------------------#

include(InstallRequiredSystemLibraries)
set(CPACK_GENERATOR "TGZ" "ZIP")
if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/VERSION) 
   file (STRINGS ${CMAKE_CURRENT_SOURCE_DIR}/VERSION CPACK_PACKAGE_VERSION)
else()
   set(CPACK_PACKAGE_VERSION "1.0.0")
endif()
include(CPack) 

#-------------------------------------------------#
#                            Generation of tests  #
#-------------------------------------------------#

if ( SBL_TESTS ) 

# list tests in Core
file(GLOB TESTS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/Core/*")
#include CMakeLists.txt
foreach(dir ${TESTS_DIR})
    file(GLOB REL_DIR RELATIVE "${dir}/tests" "${dir}/tests/*")
    if (EXISTS ${dir}/tests/${REL_DIR}/CMakeLists.txt) 
      add_subdirectory(${dir}/tests/${dir}/${REL_DIR}) 
    endif()
endforeach()

include(CTest) 

endif()

#-------------------------------------------------------#
#                            Generation of applications #
#-------------------------------------------------------#

if ( SBL_APPLICATIONS )

# list applications in Applications
file(GLOB APPLICATIONS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/Applications/*")
file(GLOB APPLICATIONS_CORE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/Core/*")

#include CMakeLists.txt
foreach(dir ${APPLICATIONS_DIR})
    file(GLOB REL_DIR RELATIVE "${dir}/src" "${dir}/src/*")
    if(EXISTS ${dir}/src/${REL_DIR}/CMakeLists.txt) 
      add_subdirectory(${dir}/src/${REL_DIR})
    endif()
endforeach()

foreach(dir ${APPLICATIONS_CORE_DIR})
    file(GLOB REL_DIR RELATIVE "${dir}/src" "${dir}/src/*")
    if(EXISTS ${dir}/src/${REL_DIR}/CMakeLists.txt) 
      add_subdirectory(${dir}/src/${REL_DIR})
    endif()
endforeach()

endif()

#-------------------------------------------------------#
#                            Generation of examples     #
#-------------------------------------------------------#

if ( SBL_EXAMPLES )

# list applications in Applications
file(GLOB EXAMPLES_DIR "${CMAKE_CURRENT_SOURCE_DIR}/Core/*")

#include CMakeLists.txt
foreach(dir ${EXAMPLES_DIR})
    file(GLOB REL_DIR RELATIVE "${dir}/examples" "${dir}/examples/*")
    if(EXISTS ${dir}/examples/${dir}/CMakeLists.txt) 
      add_subdirectory(${dir}/examples/${dir})
    endif()
endforeach()

endif()
