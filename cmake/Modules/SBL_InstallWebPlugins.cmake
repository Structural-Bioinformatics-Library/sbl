message(STATUS "Installing Web plugins into local directory...")

set(SBL_WEB_PLUGINS_DIR "$ENV{HOME}/sblwebplugins")

# Ensure target plugins directory exists
if(IS_DIRECTORY "${SBL_WEB_PLUGINS_DIR}")
  set(SBL_WEB_PLUGINS_NEW_DIR OFF)
else()
  set(SBL_WEB_PLUGINS_NEW_DIR ON)
endif()
message(STATUS "Installing Web plugins at ${SBL_WEB_PLUGINS_DIR}...")
if(SBL_WEB_PLUGINS_NEW_DIR)
  execute_process(COMMAND ${CMAKE_COMMAND} -E make_directory "${SBL_WEB_PLUGINS_DIR}")
endif()

# Copy web plugins launcher (common assets) into the target directory
set(_web_launcher_dir "${SBL_DIR}/Applications/AutoCLIP/web_plugins_launcher")
if(IS_DIRECTORY "${_web_launcher_dir}")
  message(STATUS "Copying web plugins launcher from ${_web_launcher_dir} -> ${SBL_WEB_PLUGINS_DIR}")
  execute_process(COMMAND ${CMAKE_COMMAND} -E copy_directory "${_web_launcher_dir}" "${SBL_WEB_PLUGINS_DIR}")
else()
  message(WARNING "Web plugins launcher folder not found at ${_web_launcher_dir}")
endif()

# Discover all SBL applications and core packages
file(GLOB SBL_APPLICATIONS_CONFIGURED_PACKAGES RELATIVE "${SBL_DIR}/Applications" "${SBL_DIR}/Applications/*")
file(GLOB SBL_CORE_CONFIGURED_PACKAGES RELATIVE "${SBL_DIR}/Core" "${SBL_DIR}/Core/*")

# Utility macro to derive plugin slug from run_generator.sh --plugin-name or fallback
macro(_derive_slug _step3_dir _fallback_slug _out_slug)
  set(${_out_slug} "")
  
  # Look for run_generator.sh in the plugins directory
  get_filename_component(_plugins_dir "${_step3_dir}" DIRECTORY)
  set(_run_generator "${_plugins_dir}/run_generator.sh")
  
  if(EXISTS "${_run_generator}")
    # Read the file and search for --plugin-name pattern
    file(READ "${_run_generator}" _generator_content)
    string(REGEX MATCH "--plugin-name[ \t]+([A-Za-z0-9_]+)" _match "${_generator_content}")
    if(_match)
      string(REGEX REPLACE "--plugin-name[ \t]+([A-Za-z0-9_]+)" "\\1" _plugin_name "${_match}")
      set(${_out_slug} "sbl_${_plugin_name}")
    endif()
  endif()
  
  # Fallback to old method if --plugin-name not found
  if("${${_out_slug}}" STREQUAL "")
    set(_vmd_dir "${_step3_dir}/vmd")
    set(_vmd_tar "${_step3_dir}/vmd.tar.gz")
    if(IS_DIRECTORY "${_vmd_dir}")
      file(GLOB _tcls "${_vmd_dir}/sbl_*.tcl")
      if(_tcls)
        list(GET _tcls 0 _main_tcl)
        get_filename_component(${_out_slug} "${_main_tcl}" NAME_WE)
      endif()
    elseif(EXISTS "${_vmd_tar}")
      # Extract to temp to read sbl_*.tcl
      set(_tmp "${_step3_dir}/.vmd_tmp_for_slug")
      if(EXISTS "${_tmp}")
        execute_process(COMMAND ${CMAKE_COMMAND} -E remove_directory "${_tmp}")
      endif()
      execute_process(COMMAND ${CMAKE_COMMAND} -E make_directory "${_tmp}")
      execute_process(COMMAND ${CMAKE_COMMAND} -E tar xzf "${_vmd_tar}" WORKING_DIRECTORY "${_tmp}")
      file(GLOB _tcls2 "${_tmp}/sbl_*.tcl")
      if(_tcls2)
        list(GET _tcls2 0 _main_tcl2)
        get_filename_component(${_out_slug} "${_main_tcl2}" NAME_WE)
      endif()
      execute_process(COMMAND ${CMAKE_COMMAND} -E remove_directory "${_tmp}")
    endif()
  endif()
  
  # Final fallback
  if("${${_out_slug}}" STREQUAL "")
    set(${_out_slug} "${_fallback_slug}")
  endif()
endmacro()

# Utility macro to copy the source-tree logo into the installed plugin folder
# as "icon.<ext>" so the launcher can display it without access to the source tree.
# Preference: svg > png > jpg (SVG scales best for UI icons).
macro(_copy_logo_as_icon _source_type _folder_name _target_dir)
  set(_fig_dir "${SBL_DIR}/${_source_type}/${_folder_name}/doc/SBL/${_folder_name}/fig")
  set(_logo_copied OFF)
  foreach(_ext svg png jpg)
    set(_logo_file "${_fig_dir}/${_folder_name}_logo.${_ext}")
    if(EXISTS "${_logo_file}" AND NOT _logo_copied)
      message(STATUS "  Copying logo ${_folder_name}_logo.${_ext} -> ${_target_dir}/icon.${_ext}")
      execute_process(COMMAND ${CMAKE_COMMAND} -E copy "${_logo_file}" "${_target_dir}/icon.${_ext}")
      set(_logo_copied ON)
    endif()
  endforeach()
endmacro()

# Install Applications' Web plugins (from tarball or folder) into ${SBL_WEB_PLUGINS_DIR}
foreach(app_dir ${SBL_APPLICATIONS_CONFIGURED_PACKAGES})
  set(_step3 "${SBL_DIR}/Applications/${app_dir}/plugins/step3_generated_code")
  set(_web_dir "${_step3}/web")
  set(_web_tar "${_step3}/web.tar.gz")

  if(IS_DIRECTORY "${_web_dir}" OR EXISTS "${_web_tar}")
    _derive_slug("${_step3}" "sbl_${app_dir}" _slug)
    # Validate slug
    string(REGEX MATCH "^sbl_[A-Za-z0-9_]+$" _is_valid "${_slug}")
    if(NOT _is_valid)
      message(WARNING "Invalid web plugin slug '${_slug}' for ${app_dir}; skipping")
      continue()
    endif()

    set(_target "${SBL_WEB_PLUGINS_DIR}/${_slug}")
    if(EXISTS "${_target}")
      message(STATUS "Updating Web plugin ${_slug} (Applications/${app_dir})...")
      execute_process(COMMAND ${CMAKE_COMMAND} -E remove_directory "${_target}")
    else()
      message(STATUS "Installing Web plugin ${_slug} (Applications/${app_dir})...")
    endif()

    if(EXISTS "${_web_tar}")
      execute_process(COMMAND ${CMAKE_COMMAND} -E make_directory "${_target}")
      execute_process(COMMAND ${CMAKE_COMMAND} -E tar xzf "${_web_tar}" WORKING_DIRECTORY "${_target}")
    else()
      execute_process(COMMAND ${CMAKE_COMMAND} -E copy_directory "${_web_dir}" "${_target}")
    endif()

    # Copy the source-tree logo as the plugin icon
    _copy_logo_as_icon("Applications" "${app_dir}" "${_target}")
  endif()
endforeach()

# Install Core packages' Web plugins
foreach(core_pkg ${SBL_CORE_CONFIGURED_PACKAGES})
  set(_step3 "${SBL_DIR}/Core/${core_pkg}/plugins/step3_generated_code")
  set(_web_dir "${_step3}/web")
  set(_web_tar "${_step3}/web.tar.gz")

  if(IS_DIRECTORY "${_web_dir}" OR EXISTS "${_web_tar}")
    _derive_slug("${_step3}" "sbl_${core_pkg}" _slug)
    string(REGEX MATCH "^sbl_[A-Za-z0-9_]+$" _is_valid "${_slug}")
    if(NOT _is_valid)
      message(WARNING "Invalid web plugin slug '${_slug}' for ${core_pkg}; skipping")
      continue()
    endif()

    set(_target "${SBL_WEB_PLUGINS_DIR}/${_slug}")
    if(EXISTS "${_target}")
      message(STATUS "Updating Web plugin ${_slug} (Core/${core_pkg})...")
      execute_process(COMMAND ${CMAKE_COMMAND} -E remove_directory "${_target}")
    else()
      message(STATUS "Installing Web plugin ${_slug} (Core/${core_pkg})...")
    endif()

    if(EXISTS "${_web_tar}")
      execute_process(COMMAND ${CMAKE_COMMAND} -E make_directory "${_target}")
      execute_process(COMMAND ${CMAKE_COMMAND} -E tar xzf "${_web_tar}" WORKING_DIRECTORY "${_target}")
    else()
      execute_process(COMMAND ${CMAKE_COMMAND} -E copy_directory "${_web_dir}" "${_target}")
    endif()

    # Copy the source-tree logo as the plugin icon
    _copy_logo_as_icon("Core" "${core_pkg}" "${_target}")
  endif()
endforeach()

message(STATUS "Web plugins installation complete at ${SBL_WEB_PLUGINS_DIR}")
