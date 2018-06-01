#If no path provided, create a directory where to install the plugins in the home 
file(GLOB SBL_APPLICATIONS_CONFIGURED_PACKAGES RELATIVE "${SBL_DIR}/Applications" "${SBL_DIR}/Applications/*")

set(SBL_VMD_PLUGINS "$ENV{HOME}/sblvmdplugins")
if(IS_DIRECTORY ${SBL_VMD_PLUGINS})
  set(SBL_VMD_PLUGINS_NEW_DIR OFF)
else()
  set(SBL_VMD_PLUGINS_NEW_DIR ON)
endif()
message(STATUS "Installing VMD plugins at ${SBL_VMD_PLUGINS}...")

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
  file(APPEND "${VMD_INIT_FILE}" "\n##automatically appended by the cmake script of the SBL\n")
else()
  file(APPEND "${VMD_INIT_FILE}" "##automatically appended by the cmake script of the SBL\n")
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
file(GLOB VMD_PLUGINS_ARCHIVE "${SBL_DIR}/scripts/vmd/*tgz")
foreach(dir ${SBL_APPLICATIONS_CONFIGURED_PACKAGES})
  if (EXISTS ${SBL_DIR}/Applications/${dir}/plugins/vmd) 
    file(GLOB vmd_application_plugins "${SBL_DIR}/Applications/${dir}/plugins/vmd/*tgz")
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
