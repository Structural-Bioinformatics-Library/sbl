message(STATUS "Installing PyMOL plugins via .pymolrc and local plugin directory...")

set(PYMOLRC_PATH "$ENV{HOME}/.pymolrc")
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

set(_PYMOL_FUNC_DEFS "")
set(_PYMOL_EXTENDS "")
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

        # Record for pymolrc
        if(NOT "${_PYMOL_SLUGS_LIST}" STREQUAL "")
            set(_PYMOL_SLUGS_LIST "${_PYMOL_SLUGS_LIST}, ")
        endif()
        set(_PYMOL_SLUGS_LIST "${_PYMOL_SLUGS_LIST}${_slug}")
        string(APPEND _PYMOL_FUNC_DEFS "def ${_slug}(): _sbl_load(\"${_target}\", \"${_slug}\")\n")
        string(APPEND _PYMOL_EXTENDS "cmd.extend('${_slug}', ${_slug})\n")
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

        # Record for pymolrc
        if(NOT "${_PYMOL_SLUGS_LIST}" STREQUAL "")
            set(_PYMOL_SLUGS_LIST "${_PYMOL_SLUGS_LIST}, ")
        endif()
        set(_PYMOL_SLUGS_LIST "${_PYMOL_SLUGS_LIST}${_slug}")
        string(APPEND _PYMOL_FUNC_DEFS "def ${_slug}(): _sbl_load(\"${_target}\", \"${_slug}\")\n")
        string(APPEND _PYMOL_EXTENDS "cmd.extend('${_slug}', ${_slug})\n")
    endif()
endforeach()

# Build .pymolrc content (format similar to the provided example)
set(SBL_PYMOLRC_CONTENT "# SBL PyMOL Integration\npython\nfrom pymol import cmd\nimport os, sys, types, importlib.util\n\nSBL_DIR = os.environ.get(\"SBL_DIR\")\nif not SBL_DIR:\n    print(\"❌ Error: SBL_DIR not set (export SBL_DIR=/path/to/SBL)\")\n    raise EnvironmentError(\"SBL_DIR not set\")\n\n")

string(APPEND SBL_PYMOLRC_CONTENT "def _sbl_load(base_dir: str, slug: str):\n    gui_py = os.path.join(base_dir, 'gui.py')\n    if not os.path.exists(gui_py):\n        print(f'❌ GUI not found: {gui_py}')\n        return\n    if base_dir not in sys.path:\n        sys.path.insert(0, base_dir)\n    if 'sbl_plugins' not in sys.modules:\n        parent = types.ModuleType('sbl_plugins'); parent.__path__ = []; sys.modules['sbl_plugins'] = parent\n    pkg_name = f'sbl_plugins.{slug}'\n    if pkg_name not in sys.modules:\n        pkg = types.ModuleType(pkg_name); pkg.__path__ = [base_dir]; sys.modules[pkg_name] = pkg\n    mod_name = f'{pkg_name}.gui'\n    spec = importlib.util.spec_from_file_location(mod_name, gui_py)\n    mod = importlib.util.module_from_spec(spec)\n    mod.__package__ = pkg_name\n    sys.modules[mod_name] = mod\n    spec.loader.exec_module(mod)\n\n")

string(APPEND SBL_PYMOLRC_CONTENT "${_PYMOL_FUNC_DEFS}")

string(APPEND SBL_PYMOLRC_CONTENT "def sbl_help():\n    print('🧬 SBL PyMOL Integration')\n    print(f'SBL_DIR = {SBL_DIR}')\n    print('Commands: ${_PYMOL_SLUGS_LIST}')\n\n")

string(APPEND SBL_PYMOLRC_CONTENT "${_PYMOL_EXTENDS}cmd.extend('sbl_help', sbl_help)\nprint(\"SBL commands loaded! Type 'sbl_help' for info\")\npython end\n")

# Write or update the user's .pymolrc
if(EXISTS "${PYMOLRC_PATH}")
    message(STATUS "Found existing .pymolrc at ${PYMOLRC_PATH}")
    file(READ "${PYMOLRC_PATH}" EXISTING_CONTENT)
    string(FIND "${EXISTING_CONTENT}" "# SBL PyMOL Integration" START_POS)
    # Try to find the end marker in either double-quoted (new) or single-quoted (legacy buggy) form
    string(FIND "${EXISTING_CONTENT}" "print(\"SBL commands loaded! Type 'sbl_help' for info\")" END_MARKER_POS)
    set(_END_MARKER_TEXT "print(\"SBL commands loaded! Type 'sbl_help' for info\")")
    if(NOT END_MARKER_POS GREATER -1)
        string(FIND "${EXISTING_CONTENT}" "print('SBL commands loaded! Type 'sbl_help' for info')" END_MARKER_POS)
        set(_END_MARKER_TEXT "print('SBL commands loaded! Type 'sbl_help' for info')")
    endif()
    if(START_POS GREATER -1 AND END_MARKER_POS GREATER -1)
        message(STATUS "Replacing existing SBL integration in .pymolrc...")
        string(LENGTH "${_END_MARKER_TEXT}" END_MARKER_LENGTH)
        math(EXPR END_OF_MARKER "${END_MARKER_POS} + ${END_MARKER_LENGTH}")
        string(SUBSTRING "${EXISTING_CONTENT}" ${END_OF_MARKER} -1 REMAINING_CONTENT)
        string(FIND "${REMAINING_CONTENT}" "\n" NEWLINE_OFFSET)
        if(NEWLINE_OFFSET GREATER -1)
            math(EXPR END_POS "${END_OF_MARKER} + ${NEWLINE_OFFSET} + 1")
        else()
            string(LENGTH "${EXISTING_CONTENT}" END_POS)
        endif()
        string(SUBSTRING "${EXISTING_CONTENT}" 0 ${START_POS} BEFORE_SBL)
        string(SUBSTRING "${EXISTING_CONTENT}" ${END_POS} -1 AFTER_SBL)
        set(NEW_CONTENT "${BEFORE_SBL}${SBL_PYMOLRC_CONTENT}${AFTER_SBL}")
    else()
        message(STATUS "Appending SBL integration to existing .pymolrc...")
        set(NEW_CONTENT "${EXISTING_CONTENT}\n${SBL_PYMOLRC_CONTENT}")
    endif()
    file(WRITE "${PYMOLRC_PATH}" "${NEW_CONTENT}")
    message(STATUS "Updated existing .pymolrc with SBL integration")
else()
    message(STATUS "Creating new .pymolrc at ${PYMOLRC_PATH}")
    file(WRITE "${PYMOLRC_PATH}" "${SBL_PYMOLRC_CONTENT}")
    message(STATUS "Created new .pymolrc with SBL integration")
endif()

message(STATUS "PyMOL SBL integration installation complete!")
message(STATUS "Restart PyMOL and use 'sbl_help' to see available commands")