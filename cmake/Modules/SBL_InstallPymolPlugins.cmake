message(STATUS "Installing PyMOL plugins via .pymolpluginsrc.py and local plugin directory...")

set(PYMOLPLUGINSRC_PATH "$ENV{HOME}/.pymolpluginsrc.py")
set(SBL_PYMOL_PLUGINS "$ENV{HOME}/sblpymolplugins")

# Ensure target plugins directory exists
if(IS_DIRECTORY "${SBL_PYMOL_PLUGINS}")
    set(SBL_PYMOL_PLUGINS_NEW_DIR OFF)
else()
    set(SBL_PYMOL_PLUGINS_NEW_DIR ON)
endif()
message(STATUS "Installing PyMOL plugins at ${SBL_PYMOL_PLUGINS}...")
if(SBL_PYMOL_PLUGINS_NEW_DIR)
    execute_process(COMMAND ${CMAKE_COMMAND} -E make_directory "${SBL_PYMOL_PLUGINS}")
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

set(_PYMOL_SLUGS_LIST "")

# Install Applications' PyMOL plugins (from tarball or folder) into ${SBL_PYMOL_PLUGINS}
foreach(app_dir ${SBL_APPLICATIONS_CONFIGURED_PACKAGES})
    set(_step3 "${SBL_DIR}/Applications/${app_dir}/plugins/step3_generated_code")
    set(_pymol_dir "${_step3}/pymol")
    set(_pymol_tar "${_step3}/pymol.tar.gz")

    if(IS_DIRECTORY "${_pymol_dir}" OR EXISTS "${_pymol_tar}")
        _derive_slug("${_step3}" "sbl_${app_dir}" _slug)
        # Validate slug
        string(REGEX MATCH "^sbl_[A-Za-z0-9_]+$" _is_valid "${_slug}")
        if(NOT _is_valid)
            message(WARNING "Invalid plugin slug '${_slug}' for ${app_dir}; skipping")
            continue()
        endif()

        set(_target "${SBL_PYMOL_PLUGINS}/${_slug}")
        if(EXISTS "${_target}")
            message(STATUS "Updating PyMOL plugin ${_slug} (Applications/${app_dir})...")
            execute_process(COMMAND ${CMAKE_COMMAND} -E remove_directory "${_target}")
        else()
            message(STATUS "Installing PyMOL plugin ${_slug} (Applications/${app_dir})...")
        endif()

        if(EXISTS "${_pymol_tar}")
            execute_process(COMMAND ${CMAKE_COMMAND} -E make_directory "${_target}")
            execute_process(COMMAND ${CMAKE_COMMAND} -E tar xzf "${_pymol_tar}" WORKING_DIRECTORY "${_target}")
        else()
            execute_process(COMMAND ${CMAKE_COMMAND} -E copy_directory "${_pymol_dir}" "${_target}")
        endif()

        # Record slug for list
        if(NOT "${_PYMOL_SLUGS_LIST}" STREQUAL "")
            set(_PYMOL_SLUGS_LIST "${_PYMOL_SLUGS_LIST}, ")
        endif()
        set(_PYMOL_SLUGS_LIST "${_PYMOL_SLUGS_LIST}${_slug}")
    endif()
endforeach()

# Install Core packages' PyMOL plugins
foreach(core_pkg ${SBL_CORE_CONFIGURED_PACKAGES})
    set(_step3 "${SBL_DIR}/Core/${core_pkg}/plugins/step3_generated_code")
    set(_pymol_dir "${_step3}/pymol")
    set(_pymol_tar "${_step3}/pymol.tar.gz")

    if(IS_DIRECTORY "${_pymol_dir}" OR EXISTS "${_pymol_tar}")
        _derive_slug("${_step3}" "sbl_${core_pkg}" _slug)
        string(REGEX MATCH "^sbl_[A-Za-z0-9_]+$" _is_valid "${_slug}")
        if(NOT _is_valid)
            message(WARNING "Invalid plugin slug '${_slug}' for ${core_pkg}; skipping")
            continue()
        endif()

        set(_target "${SBL_PYMOL_PLUGINS}/${_slug}")
        if(EXISTS "${_target}")
            message(STATUS "Updating PyMOL plugin ${_slug} (Core/${core_pkg})...")
            execute_process(COMMAND ${CMAKE_COMMAND} -E remove_directory "${_target}")
        else()
            message(STATUS "Installing PyMOL plugin ${_slug} (Core/${core_pkg})...")
        endif()

        if(EXISTS "${_pymol_tar}")
            execute_process(COMMAND ${CMAKE_COMMAND} -E make_directory "${_target}")
            execute_process(COMMAND ${CMAKE_COMMAND} -E tar xzf "${_pymol_tar}" WORKING_DIRECTORY "${_target}")
        else()
            execute_process(COMMAND ${CMAKE_COMMAND} -E copy_directory "${_pymol_dir}" "${_target}")
        endif()

        # Record slug for list
        if(NOT "${_PYMOL_SLUGS_LIST}" STREQUAL "")
            set(_PYMOL_SLUGS_LIST "${_PYMOL_SLUGS_LIST}, ")
        endif()
        set(_PYMOL_SLUGS_LIST "${_PYMOL_SLUGS_LIST}${_slug}")
    endif()
endforeach()

# Generate .pymolpluginsrc.py if it doesn't exist
if(EXISTS "${PYMOLPLUGINSRC_PATH}")
    message(STATUS "Found existing .pymolpluginsrc.py at ${PYMOLPLUGINSRC_PATH}, skipping generation. Add '${SBL_PYMOL_PLUGINS}' to its startup path manually if needed.")
else()
    message(STATUS "Creating .pymolpluginsrc.py at ${PYMOLPLUGINSRC_PATH}")
    set(PYMOLPLUGINSRC_CONTENT "# AUTOGENERATED BY SBL
try:
  import pymol.plugins
  pymol.plugins.autoload = {}
  pymol.plugins.preferences = {'instantsave': True, 'verbose': False}
  pymol.plugins.set_startup_path( ['${SBL_PYMOL_PLUGINS}'] , False)
except:
  import os
  print(\"Error while loading \" + os.path.abspath(__script__))
")
    file(WRITE "${PYMOLPLUGINSRC_PATH}" "${PYMOLPLUGINSRC_CONTENT}")
    message(STATUS "Created .pymolpluginsrc.py with SBL plugin path")
endif()

message(STATUS "PyMOL SBL integration installation complete!")
message(STATUS "Installed plugins: ${_PYMOL_SLUGS_LIST}")
message(STATUS "Restart PyMOL to load the plugins from ${SBL_PYMOL_PLUGINS}")