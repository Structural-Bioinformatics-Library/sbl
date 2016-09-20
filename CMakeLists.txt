project(sbl)

cmake_minimum_required(VERSION 2.6)

if(NOT SBL_DIR)
  set(SBL_DIR ${CMAKE_CURRENT_SOURCE_DIR})
endif()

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

  #If no path provided, create a directory where to install the plugins in the home 
  if(IS_DIRECTORY ${SBL_VMD_PLUGINS})
  else()
    set(SBL_VMD_PLUGINS "$ENV{HOME}/sblvmdplugins")
    if(IS_DIRECTORY ${SBL_VMD_PLUGINS})

    else()
      set(SBL_VMD_PLUGINS_NEW_DIR ON)
    endif()
  endif() 

  if(SBL_VMD_PLUGINS_NEW_DIR)
    message(STATUS "Creating VMD plugins directory at ${SBL_VMD_PLUGINS}...")
    execute_process(COMMAND ${CMAKE_COMMAND} -E make_directory "${SBL_VMD_PLUGINS}")
  endif()
  if(WIN32 OR WIN64)
    set(VMD_INIT_FILE "$ENV{HOME}/vmd.rc")
  else()
    set(VMD_INIT_FILE "$ENV{HOME}/.vmdrc")
  endif()
  if(EXISTS ${VMD_INIT_FILE})
    file(APPEND "${VMD_INIT_FILE}" "##automatically appended by the cmake script of the SBL")
  else()
    file(APPEND "${VMD_INIT_FILE}" "##automatically appended by the cmake script of the SBL")
    file(APPEND "${VMD_INIT_FILE}" "light 0 on\n")
    file(APPEND "${VMD_INIT_FILE}" "light 1 on\n")
    file(APPEND "${VMD_INIT_FILE}" "light 2 off\n\n")
    file(APPEND "${VMD_INIT_FILE}" "light 3 off\n\n")
    file(APPEND "${VMD_INIT_FILE}" "menu main     move 5   225\n")
    file(APPEND "${VMD_INIT_FILE}" "menu display  move 395 30\n")
    file(APPEND "${VMD_INIT_FILE}" "menu graphics move 395 500\n")
    file(APPEND "${VMD_INIT_FILE}" "menu color    move 125 225\n")
    file(APPEND "${VMD_INIT_FILE}" "menu files    move 125 325\n")
    file(APPEND "${VMD_INIT_FILE}" "menu labels   move 125 525\n")
    file(APPEND "${VMD_INIT_FILE}" "menu render   move 125 525\n\n")
    file(APPEND "${VMD_INIT_FILE}" "menu main      on\n\n")
  endif()
  if(SBL_VMD_PLUGINS_NEW_DIR)
    if(WIN32 OR WIN64)
      file(APPEND "${VMD_INIT_FILE}" "set auto_path [linsert $auto_path 0 {C:\sblvmdplugins}]\n")
    else()
      file(APPEND "${VMD_INIT_FILE}" "set auto_path [linsert $auto_path 0 [file join $ENV{HOME} sblvmdplugins]]\n")
    endif()
  endif()
  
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
    execute_process(COMMAND ${CMAKE_COMMAND} -E tar xzf "${plugin}")

    string(REGEX MATCHALL "[^/]+" plugin_regex ${plugin})

    list(LENGTH plugin_regex num)
    list(GET plugin_regex -1 plugin_archive)

    string(REPLACE ".tgz" "" plugin_name ${plugin_archive})
    file(GLOB plugin_dir RELATIVE "${CMAKE_CURRENT_BINARY_DIR}" "${CMAKE_CURRENT_BINARY_DIR}/${plugin_name}*")

    #move the plugins in VMD directory
    if(NOT EXISTS "${SBL_VMD_PLUGINS}/${plugin_dir}")
      message(STATUS "Installing VMD plugin ${plugin_name}...")
      execute_process(COMMAND ${CMAKE_COMMAND} -E copy_directory "${CMAKE_CURRENT_BINARY_DIR}/${plugin_dir}" "${SBL_VMD_PLUGINS}/${plugin_dir}")
      file(STRINGS "${CMAKE_CURRENT_BINARY_DIR}/${plugin_dir}/pkgIndex.tcl" vmd_install_extension_comment LIMIT_COUNT "1")
      string(REPLACE "#" "" vmd_install_extension ${vmd_install_extension_comment})
      if(WIN32 OR WIN64)
	file(APPEND "$ENV{HOME}/vmd.rc" "${vmd_install_extension}\n")
      else()
	file(APPEND "$ENV{HOME}/.vmdrc" "${vmd_install_extension}\n")
      endif()
    else()
      message(STATUS "Updating VMD plugin ${plugin_name}...")
      execute_process(COMMAND ${CMAKE_COMMAND} -E copy_directory "${CMAKE_CURRENT_BINARY_DIR}/${plugin_dir}" "${SBL_VMD_PLUGINS}/${plugin_dir}")
    endif()

  endforeach()

endif()

if ( SBL_PYMOL_PLUGINS )

  message(STATUS "Installing PyMOL plugins...")
  #prepare the pymol plugin directory
  if (EXISTS ${SBL_PYMOL_PLUGINS} )
  else()
    set(SBL_PYMOL_PLUGINS "$ENV{HOME}/.pymol/startup/SBL")
    if (EXISTS ${SBL_PYMOL_PLUGINS} )
    else()
      message(STATUS "Creating PyMOL plugins directory at ${SBL_PYMOL_PLUGINS}...")
      execute_process(COMMAND ${CMAKE_COMMAND} -E make_directory "${SBL_PYMOL_PLUGINS}")
    endif()
  endif()

  #prepare the init script for loading the plugins
  if (EXISTS ${SBL_PYMOL_PLUGINS}/__init__.py)
  else()
    message(STATUS "Initializing PyMOL plugins directory at ${SBL_PYMOL_PLUGINS}...")
    execute_process(COMMAND {CMAKE_COMMAND} -E touch "${SBL_PYMOL_PLUGINS}/__init__.py")
    file(APPEND "${SBL_PYMOL_PLUGINS}/__init__.py" "import tkSimpleDialog\n")
    file(APPEND "${SBL_PYMOL_PLUGINS}/__init__.py" "import tkMessageBox\n")
    file(APPEND "${SBL_PYMOL_PLUGINS}/__init__.py" "from pymol import cmd\n")
    file(APPEND "${SBL_PYMOL_PLUGINS}/__init__.py" "import sys, urllib2, zlib\n\n")
    file(APPEND "${SBL_PYMOL_PLUGINS}/__init__.py" "def __init__(self):\n")
    file(APPEND "${SBL_PYMOL_PLUGINS}/__init__.py" "   self.menuBar.addcascademenu('Plugin','SBL')\n")    
  endif()
  
  
  foreach(dir ${SBL_APPLICATIONS_CONFIGURED_PACKAGES})
    
    # list uninstalled PyMOL plugins of each application
    set(PYMOL_PLUGINS_TO_ADD "")
    set(INSTALLED_PYMOL_PLUGINS "")
    if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/plugins/pymol) 
      file(GLOB pymol_application_plugins RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/plugins/pymol" "${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/plugins/pymol/*py")
      foreach(plugin ${pymol_application_plugins})
	if (EXISTS "${SBL_PYMOL_PLUGINS}/${plugin}")
	  set(INSTALLED_PYMOL_PLUGINS "${INSTALLED_PYMOL_PLUGINS}" "${plugin}")
	  message(STATUS "Updating ${plugin} from ${short_application_name}...")
	  execute_process(COMMAND ${CMAKE_COMMAND} -E copy "${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/plugins/pymol/${plugin}" "${SBL_PYMOL_PLUGINS}/")
	else()
	  set(PYMOL_PLUGINS_TO_ADD "${PYMOL_PLUGINS_TO_ADD}" "${plugin}")
	  file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/plugins/pymol/${plugin}" short_application_name_comment LIMIT_COUNT "1")
	  string(REPLACE "#" "" short_application_name ${short_application_name_comment})
	endif()
      endforeach()
      list(LENGTH PYMOL_PLUGINS_TO_ADD NUMBER_OF_PYMOL_PLUGINS_TO_ADD)
      list(LENGTH INSTALLED_PYMOL_PLUGINS NUMBER_OF_INSTALLED_PYMOL_PLUGINS)
      if(${NUMBER_OF_PYMOL_PLUGINS_TO_ADD} GREATER 0)
	message(STATUS "Installing new PyMOL plugins from ${short_application_name}...")
	if(${NUMBER_OF_INSTALLED_PYMOL_PLUGINS} EQUAL 0)
	  file(APPEND "${SBL_PYMOL_PLUGINS}/__init__.py" "   self.menuBar.addcascademenu('SBL','${short_application_name}')\n\n")    	  
	endif()
	foreach(plugin ${PYMOL_PLUGINS_TO_ADD})
	  string(REPLACE ".py" "" plugin_name ${plugin})
	  file(APPEND "${SBL_PYMOL_PLUGINS}/__init__.py" "   import ${plugin_name}\n")   
	  file(APPEND "${SBL_PYMOL_PLUGINS}/__init__.py" "   self.menuBar.addmenuitem('${short_application_name}', 'command', '${plugin_name}', label = '${plugin_name}', command = lambda s=self : ${plugin_name}.run(s))\n\n")
	  message(STATUS "Installing ${plugin} from ${short_application_name}...")
	  execute_process(COMMAND ${CMAKE_COMMAND} -E copy "${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/plugins/pymol/${plugin}" "${SBL_PYMOL_PLUGINS}/")
	endforeach()
      endif()
    endif()
  endforeach()

endif()

if( SBL_DOWNLOAD_PROGRAMS_LINUX )
    
  if (EXISTS ${SBL_DOWNLOAD_PROGRAMS_LINUX} )
  else()
    set(SBL_DOWNLOAD_PROGRAMS_LINUX "${CMAKE_INSTALL_PREFIX}/bin")
  endif()
  
  #prepare the pymol plugin directory
    set(DOWNLOAD_LIST "sbl-intervor-linux-64.tgz" "sbl-bif-linux-64.tgz" "sbl-ballcovor-linux-64.tgz" "sbl-vorlume-linux-64.tgz" "sbl-vorshell-bp-linux-64.tgz" "sbl-compatch-linux-64.tgz" "sbl-conf-ensemble-analysis-linux-64.tgz" "sbl-conf-ensemble-comparison-linux-64.tgz" "sbl-tg-builder-linux-64.tgz" "sbl-energy-landscape-analysis-linux-64.tgz" "sbl-energy-landscape-comparison-linux-64.tgz" "sbl-landexp-linux-64.tgz")
    foreach(application_archive ${DOWNLOAD_LIST})
      message(STATUS "Downloading ${application_archive} ...")
      file(DOWNLOAD "http://sbl.inria.fr/archives/applications/${application_archive}" "${CMAKE_CURRENT_BINARY_DIR}/${application_archive}" SHOW_PROGRESS)
      execute_process(COMMAND ${CMAKE_COMMAND} -E tar xzf "${CMAKE_CURRENT_BINARY_DIR}/${application_archive}")
      string(REPLACE ".tgz" "" application_dir ${application_archive})
      file(GLOB sbl_programs "${CMAKE_CURRENT_BINARY_DIR}/${application_dir}/*")
      foreach(sbl_program ${sbl_programs})
        execute_process(COMMAND ${CMAKE_COMMAND} -E copy "${sbl_program}" "${SBL_DOWNLOAD_PROGRAMS_LINUX}/")
      endforeach()
    endforeach()

endif()

if( SBL_DOWNLOAD_PROGRAMS_MACOS )

  if (EXISTS ${SBL_DOWNLOAD_PROGRAMS_MACOS} )
  else()
    set(SBL_DOWNLOAD_PROGRAMS_MACOS "${CMAKE_INSTALL_PREFIX}/bin")
  endif()

  #prepare the pymol plugin directory
    set(DOWNLOAD_LIST "sbl-intervor-macos.tgz" "sbl-bif-macos.tgz" "sbl-ballcovor-macos.tgz" "sbl-vorlume-macos.tgz" "sbl-vorshell-bp-macos.tgz" "sbl-compatch-macos.tgz" "sbl-conf-ensemble\
-analysis-macos.tgz" "sbl-conf-ensemble-comparison-macos.tgz" "sbl-tg-builder-macos.tgz" "sbl-energy-landscape-analysis-macos.tgz" "sbl-energy-landscape-comparison-macos.tgz" "sbl-landexp-macos.tgz" )
    foreach(application_archive ${DOWNLOAD_LIST})
      message(STATUS "Downloading ${application_archive} ...")
      file(DOWNLOAD "http://sbl.inria.fr/archives/applications/${application_archive}" "${CMAKE_CURRENT_BINARY_DIR}/${application_archive}" SHOW_PROGRESS)
      execute_process(COMMAND ${CMAKE_COMMAND} -E tar xzf "${CMAKE_CURRENT_BINARY_DIR}/${application_archive}")
      string(REPLACE ".tgz" "" application_dir ${application_archive})
      file(GLOB sbl_programs "${CMAKE_CURRENT_BINARY_DIR}/${application_dir}/*")
      foreach(sbl_program ${sbl_programs})
        execute_process(COMMAND ${CMAKE_COMMAND} -E copy "${sbl_program}" "${SBL_DOWNLOAD_PROGRAMS_MACOS}/")
      endforeach()
    endforeach()

endif()


include(CTest) 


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

#-------------------------------------------------------#

# uninstall target
configure_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/Modules/cmake_uninstall.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/cmake_uninstall.cmake"
    IMMEDIATE @ONLY)

add_custom_target(uninstall
    COMMAND ${CMAKE_COMMAND} -P ${CMAKE_CURRENT_BINARY_DIR}/cmake_uninstall.cmake)
