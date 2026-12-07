#If no path provided, create a directory where to install the plugins in the home 
# Install VMD plugins:
#   Applications/<App>/plugins/step3_generated_code/vmd
#
# Each such folder is installed under: $HOME/sblvmdplugins/<App>_vmd

file(GLOB SBL_APPLICATIONS_CONFIGURED_PACKAGES RELATIVE "${SBL_DIR}/Applications" "${SBL_DIR}/Applications/*")
file(GLOB SBL_CORE_CONFIGURED_PACKAGES RELATIVE "${SBL_DIR}/Core" "${SBL_DIR}/Core/*")

set(SBL_VMD_PLUGINS "$ENV{HOME}/sblvmdplugins")
if(IS_DIRECTORY "${SBL_VMD_PLUGINS}")
  set(SBL_VMD_PLUGINS_NEW_DIR OFF)
else()
  set(SBL_VMD_PLUGINS_NEW_DIR ON)
endif()
message(STATUS "Installing VMD plugins at ${SBL_VMD_PLUGINS}...")

# Utility macro to derive plugin name from run_generator.sh --plugin-name or fallback
macro(_derive_vmd_plugin_name _step3_dir _fallback_name _out_name)
  set(${_out_name} "")
  
  # Look for run_generator.sh in the plugins directory
  get_filename_component(_plugins_dir "${_step3_dir}" DIRECTORY)
  set(_run_generator "${_plugins_dir}/run_generator.sh")
  
  if(EXISTS "${_run_generator}")
    # Read the file and search for --plugin-name pattern
    file(READ "${_run_generator}" _generator_content)
    string(REGEX MATCH "--plugin-name[ \t]+([A-Za-z0-9_]+)" _match "${_generator_content}")
    if(_match)
      string(REGEX REPLACE "--plugin-name[ \t]+([A-Za-z0-9_]+)" "\\1" _plugin_name "${_match}")
      set(${_out_name} "sbl_${_plugin_name}")
    endif()
  endif()
  
  # Fallback to old method if --plugin-name not found
  if("${${_out_name}}" STREQUAL "")
    set(${_out_name} "${_fallback_name}")
  endif()
endmacro()

if(SBL_VMD_PLUGINS_NEW_DIR)
  message(STATUS "Creating VMD plugins directory at ${SBL_VMD_PLUGINS}...")
  execute_process(COMMAND ${CMAKE_COMMAND} -E make_directory "${SBL_VMD_PLUGINS}")
endif()

if(WIN32 OR WIN64)
  set(VMD_INIT_FILE "$ENV{HOME}/vmd.rc")
else()
  set(VMD_INIT_FILE "$ENV{HOME}/.vmdrc")
endif()

# Timestamp
string(TIMESTAMP CURRENT_TIMESTAMP "%Y-%m-%d %H:%M:%S")

# Read existing VMD init (or seed)
if(EXISTS "${VMD_INIT_FILE}")
  file(READ "${VMD_INIT_FILE}" old_vmd_content)
else()
  set(old_vmd_content
"light 0 on
light 1 on
light 2 off

light 3 off

menu main     move 5   225
menu display  move 395 30
menu graphics move 395 500
menu color    move 125 225
menu files    move 125 325
menu labels   move 125 525
menu render   move 125 525

menu main      on

")
endif()

set(new_vmd_content "")

# Socket server block (only once)
string(FIND "${old_vmd_content}" "SBL_SOCKET_STARTED" socket_server_exists)
if(socket_server_exists EQUAL -1)
  message(STATUS "Adding SBL socket server configuration to VMD init file...")
  string(APPEND new_vmd_content [=[

# Start the SBL socket server once, on port 5555
if {![info exists ::SBL_SOCKET_STARTED]} {
  if {[catch {socket -server ::sbl_socket_server 5555} err]} {
    puts "SBL socket server failed on port 5555: $err"
  } else {
    set ::SBL_SOCKET_STARTED 1
    puts "SBL socket server listening on port 5555"
  }

  proc ::sbl_socket_server {sock addr port} {
    fconfigure $sock -buffering line -eofchar {}
    fileevent  $sock readable [list ::sbl_socket_eval $sock]
  }

  proc ::sbl_socket_eval {sock} {
    if {[eof $sock]} { catch {close $sock}; return }
    if {[gets $sock line] < 0} { return }
    if {[catch {uplevel #0 $line} result]} {
      puts "VMD socket eval failed: $result"
      # Best-effort response for clients that expect a reply.
      catch {puts $sock "SBL_ERROR: $result"}
      catch {flush $sock}
    } else {
      puts "VMD socket eval success: $line"
      # Best-effort response for clients that expect a reply.
      # Keep it to a single line for simple socket clients.
      set _resp [string map {"\n" " " "\r" " "} $result]
      catch {puts $sock $_resp}
      catch {flush $sock}
    }
  }
}

]=])
else()
  message(STATUS "SBL socket server already configured.")
endif()

# Socket response behavior (upgrade-in-place; safe to append)
if(NOT socket_server_exists EQUAL -1)
  string(FIND "${old_vmd_content}" "SBL_SOCKET_RESPONSE_V2" socket_response_exists)
  if(socket_response_exists EQUAL -1)
    message(STATUS "Upgrading SBL socket server to return responses (v2)...")
    string(APPEND new_vmd_content [=[

# Upgrade: make the SBL socket server return one-line responses (v2)
# SBL_SOCKET_RESPONSE_V2
proc ::sbl_socket_eval {sock} {
    if {[eof $sock]} { catch {close $sock}; return }
    if {[gets $sock line] < 0} { return }
    if {[catch {uplevel #0 $line} result]} {
        puts "VMD socket eval failed: $result"
        catch {puts $sock "SBL_ERROR: $result"}
        catch {flush $sock}
    } else {
        puts "VMD socket eval success: $line"
        set _resp [string map {"\n" " " "\r" " "} $result]
        catch {puts $sock $_resp}
        catch {flush $sock}
    }
}

]=])
  else()
    message(STATUS "SBL socket server response patch (v2) already present.")
  endif()
endif()

# auto_path (only once)
string(FIND "${old_vmd_content}" "sblvmdplugins" auto_path_exists)
if(auto_path_exists EQUAL -1)
  message(STATUS "Adding sblvmdplugins to auto_path...")
  if(WIN32 OR WIN64)
    string(APPEND new_vmd_content "set auto_path [linsert $auto_path 0 {C:\\sblvmdplugins}]\n")
  else()
    string(APPEND new_vmd_content "set auto_path [linsert $auto_path 0 [file join $ENV{HOME} sblvmdplugins]]\n")
  endif()
else()
  message(STATUS "auto_path already contains sblvmdplugins.")
endif()

# Define a convenience proc in VMD init to visualize SBL .vmd scripts from a post directory
string(FIND "${old_vmd_content}" "proc vmd_visualize_sbl_plugin" has_visualize_proc)
if(has_visualize_proc EQUAL -1)
  message(STATUS "Adding vmd_visualize_sbl_plugin proc to VMD init file...")
  string(APPEND new_vmd_content
"\n# Convenience: Load and run SBL .vmd scripts from a post directory\n"
"if {[info commands vmd_visualize_sbl_plugin] eq \"\"} {\n"
"    proc vmd_visualize_sbl_plugin {post_dir} {\n"
"        # Delete all existing molecules to start with a clean slate\n"
"        set num_mols [molinfo num]\n"
"        if {$num_mols > 0} {\n"
"            puts \"INFO: Deleting $num_mols existing molecule(s)\"\n"
"            for {set i [expr $num_mols - 1]} {$i >= 0} {incr i -1} {\n"
"                mol delete $i\n"
"            }\n"
"        }\n\n"
"        # Collect .vmd files; sort for deterministic order\n"
"        set pattern [file join $post_dir \"*.vmd\"]\n"
"        set vmd_files [lsort -dictionary [glob -nocomplain -- $pattern]]\n\n"
"        if {[llength $vmd_files] == 0} {\n"
"            puts \"INFO: No VMD command files found matching $pattern\"\n"
"            return\n"
"        }\n\n"
"        foreach f $vmd_files {\n"
"            puts \"INFO: Sourcing VMD command file $f\"\n"
"            source $f\n"
"        }\n"
"    }\n"
"}\n\n")
else()
  message(STATUS "vmd_visualize_sbl_plugin proc already present in VMD init.")
endif()

# Discover ONLY new-structure plugin folders or tarballs
set(NEW_PLUGIN_FOLDERS)
set(NEW_PLUGIN_TARBALLS)

foreach(app ${SBL_APPLICATIONS_CONFIGURED_PACKAGES})
  set(app_step3_dir "${SBL_DIR}/Applications/${app}/plugins/step3_generated_code")
  set(app_vmd_dir "${app_step3_dir}/vmd")
  set(app_vmd_tar "${app_step3_dir}/vmd.tar.gz")

  if(IS_DIRECTORY "${app_vmd_dir}")
    list(APPEND NEW_PLUGIN_FOLDERS "${app_vmd_dir}")
  endif()

  if(EXISTS "${app_vmd_tar}")
    list(APPEND NEW_PLUGIN_TARBALLS "${app_vmd_tar}")
  endif()
endforeach()

# Also check Core packages for VMD plugins
foreach(core_pkg ${SBL_CORE_CONFIGURED_PACKAGES})
  set(core_step3_dir "${SBL_DIR}/Core/${core_pkg}/plugins/step3_generated_code")
  set(core_vmd_dir "${core_step3_dir}/vmd")
  set(core_vmd_tar "${core_step3_dir}/vmd.tar.gz")

  if(IS_DIRECTORY "${core_vmd_dir}")
    list(APPEND NEW_PLUGIN_FOLDERS "${core_vmd_dir}")
  endif()

  if(EXISTS "${core_vmd_tar}")
    list(APPEND NEW_PLUGIN_TARBALLS "${core_vmd_tar}")
  endif()
endforeach()

if(NOT NEW_PLUGIN_FOLDERS AND NOT NEW_PLUGIN_TARBALLS)
  message(STATUS "No new-structure VMD plugin folders or tarballs found.")
endif()

# First, install plugins from tarballs if present (preferred when both exist)
foreach(plugin_tar ${NEW_PLUGIN_TARBALLS})
  # Determine a base name from application/core path for temporary extraction and fallback
  set(_base_name "unknown")
  if("${plugin_tar}" MATCHES ".*/Applications/([^/]+)/plugins/step3_generated_code/vmd.tar.gz$")
    string(REGEX REPLACE ".*/Applications/([^/]+)/plugins/step3_generated_code/vmd.tar.gz$" "\\1" _base_name "${plugin_tar}")
  elseif("${plugin_tar}" MATCHES ".*/Core/([^/]+)/plugins/step3_generated_code/vmd.tar.gz$")
    string(REGEX REPLACE ".*/Core/([^/]+)/plugins/step3_generated_code/vmd.tar.gz$" "\\1" _base_name "${plugin_tar}")
  endif()

  # Extract to a temporary directory first (tar contains only the contents of vmd/)
  set(_tmp_dir "${SBL_VMD_PLUGINS}/.${_base_name}_vmd_tmp")
  if(EXISTS "${_tmp_dir}")
    execute_process(COMMAND ${CMAKE_COMMAND} -E remove_directory "${_tmp_dir}")
  endif()
  execute_process(COMMAND ${CMAKE_COMMAND} -E make_directory "${_tmp_dir}")
  execute_process(
    COMMAND ${CMAKE_COMMAND} -E tar xzf "${plugin_tar}"
    WORKING_DIRECTORY "${_tmp_dir}"
  )

  # Derive install directory name: first try --plugin-name from run_generator.sh, then sbl_*.tcl NAME_WE, fallback to <base>_vmd
  _derive_vmd_plugin_name("${_tmp_dir}" "" _plugin_name_from_generator)
  if(NOT "${_plugin_name_from_generator}" STREQUAL "")
    set(plugin_name "${_plugin_name_from_generator}")
  else()
    file(GLOB _tmp_scripts "${_tmp_dir}/sbl_*.tcl")
    if(_tmp_scripts)
      list(GET _tmp_scripts 0 _main_script)
      get_filename_component(plugin_name "${_main_script}" NAME_WE)
    else()
      set(plugin_name "${_base_name}_vmd")
      message(WARNING "No sbl_*.tcl found inside tarball ${plugin_tar}; using fallback name ${plugin_name}")
    endif()
  endif()

  set(_final_dir "${SBL_VMD_PLUGINS}/${plugin_name}")
  if(EXISTS "${_final_dir}")
    message(STATUS "Updating VMD plugin ${plugin_name} (from ${plugin_tar})...")
    execute_process(COMMAND ${CMAKE_COMMAND} -E remove_directory "${_final_dir}")
  else()
    message(STATUS "Installing VMD plugin ${plugin_name} (from ${plugin_tar})...")
  endif()

  # Move extracted content to final location
  execute_process(COMMAND ${CMAKE_COMMAND} -E rename "${_tmp_dir}" "${_final_dir}")

  # Register extension lines.
  # For known SBL plugins we register a hard-coded, ordered menu list later,
  # so skip registering them here (avoids non-deterministic ordering).
  set(_is_known_sbl_plugin OFF)
  if(plugin_name STREQUAL "sbl_alphafold_dbrun" OR
     plugin_name STREQUAL "sbl_bif_chainsW_atomic" OR
     plugin_name STREQUAL "sbl_intervor_ABW_atomic" OR
     plugin_name STREQUAL "sbl_misa" OR
     plugin_name STREQUAL "sbl_kpax" OR
     plugin_name STREQUAL "sbl_spectraldom" OR
     plugin_name STREQUAL "sbl_vorlume_pdb" OR
     plugin_name STREQUAL "sbl_tripeptide_loop_closure")
    set(_is_known_sbl_plugin ON)
  endif()

  if(NOT _is_known_sbl_plugin)
    # Fallback: register extension from pkgIndex.tcl (first line) in the installed folder
    if(EXISTS "${_final_dir}/pkgIndex.tcl")
      file(STRINGS "${_final_dir}/pkgIndex.tcl" vmd_install_extension_comment LIMIT_COUNT 1)
      string(REPLACE "#" "" vmd_install_extension "${vmd_install_extension_comment}")

      if(NOT vmd_install_extension STREQUAL "")
        string(FIND "${old_vmd_content}" "${vmd_install_extension}" ext_in_old)
        string(FIND "${new_vmd_content}" "${vmd_install_extension}" ext_in_new)
        if(ext_in_old EQUAL -1 AND ext_in_new EQUAL -1)
          string(APPEND new_vmd_content "${vmd_install_extension}\n")
          message(STATUS "Registered plugin extension: ${vmd_install_extension}")
        else()
          message(STATUS "Extension already present, skipping: ${vmd_install_extension}")
        endif()
      else()
        message(WARNING "Empty first line in pkgIndex.tcl for installed plugin ${plugin_name}")
      endif()
    else()
      message(WARNING "pkgIndex.tcl not found after extracting ${plugin_tar} to ${_final_dir}")
    endif()
  endif()
endforeach()

# Then, install each new plugin from folder (derive install name from --plugin-name or sbl_*.tcl)
foreach(plugin_folder ${NEW_PLUGIN_FOLDERS})
  # Derive install directory name: first try --plugin-name from run_generator.sh
  _derive_vmd_plugin_name("${plugin_folder}" "" _plugin_name_from_generator)
  if(NOT "${_plugin_name_from_generator}" STREQUAL "")
    set(plugin_name "${_plugin_name_from_generator}")
  else()
    # Find primary sbl_*.tcl script(s)
    file(GLOB plugin_scripts "${plugin_folder}/sbl_*.tcl")

    if(plugin_scripts)
      # Take the first matching script to derive the install directory name
      list(GET plugin_scripts 0 main_plugin_script)
      get_filename_component(plugin_name "${main_plugin_script}" NAME_WE)
    else()
      # Fallback: derive from application or core folder name (warn)
      if("${plugin_folder}" MATCHES ".*/Applications/([^/]+)/plugins/step3_generated_code/vmd$")
        string(REGEX REPLACE ".*/Applications/([^/]+)/plugins/step3_generated_code/vmd$" "\\1" app_name "${plugin_folder}")
        set(plugin_name "${app_name}_vmd")
      elseif("${plugin_folder}" MATCHES ".*/Core/([^/]+)/plugins/step3_generated_code/vmd$")
        string(REGEX REPLACE ".*/Core/([^/]+)/plugins/step3_generated_code/vmd$" "\\1" core_name "${plugin_folder}")
        set(plugin_name "${core_name}_vmd")
      else()
        set(plugin_name "unknown_vmd")
      endif()
      message(WARNING "No sbl_*.tcl script found in ${plugin_folder}; using fallback name ${plugin_name}")
    endif()
  endif()

  if(EXISTS "${SBL_VMD_PLUGINS}/${plugin_name}")
    message(STATUS "Updating VMD plugin ${plugin_name} (from ${plugin_folder})...")
    execute_process(COMMAND ${CMAKE_COMMAND} -E remove_directory "${SBL_VMD_PLUGINS}/${plugin_name}")
  else()
    message(STATUS "Installing VMD plugin ${plugin_name} (from ${plugin_folder})...")
  endif()

  execute_process(COMMAND ${CMAKE_COMMAND} -E copy_directory "${plugin_folder}" "${SBL_VMD_PLUGINS}/${plugin_name}")

  # Register extension lines.
  # For known SBL plugins we register a hard-coded, ordered menu list later,
  # so skip registering them here (avoids non-deterministic ordering).
  set(_is_known_sbl_plugin OFF)
  if(plugin_name STREQUAL "sbl_alphafold_dbrun" OR
     plugin_name STREQUAL "sbl_bif_chainsW_atomic" OR
     plugin_name STREQUAL "sbl_intervor_ABW_atomic" OR
     plugin_name STREQUAL "sbl_misa" OR
     plugin_name STREQUAL "sbl_kpax" OR
     plugin_name STREQUAL "sbl_spectraldom" OR
     plugin_name STREQUAL "sbl_vorlume_pdb" OR
     plugin_name STREQUAL "sbl_tripeptide_loop_closure")
    set(_is_known_sbl_plugin ON)
  endif()

  if(NOT _is_known_sbl_plugin)
    # Fallback: Register extension from pkgIndex.tcl (first line)
    if(EXISTS "${plugin_folder}/pkgIndex.tcl")
      file(STRINGS "${plugin_folder}/pkgIndex.tcl" vmd_install_extension_comment LIMIT_COUNT 1)
      string(REPLACE "#" "" vmd_install_extension "${vmd_install_extension_comment}")

      if(NOT vmd_install_extension STREQUAL "")
        string(FIND "${old_vmd_content}" "${vmd_install_extension}" ext_in_old)
        string(FIND "${new_vmd_content}" "${vmd_install_extension}" ext_in_new)
        if(ext_in_old EQUAL -1 AND ext_in_new EQUAL -1)
          string(APPEND new_vmd_content "${vmd_install_extension}\n")
          message(STATUS "Registered plugin extension: ${vmd_install_extension}")
        else()
          message(STATUS "Extension already present, skipping: ${vmd_install_extension}")
        endif()
      else()
        message(WARNING "Empty first line in pkgIndex.tcl for ${plugin_folder}")
      endif()
    else()
      message(WARNING "pkgIndex.tcl not found in ${plugin_folder}")
    endif()
  endif()
endforeach()

# Register known SBL plugins using a fixed, user-defined order and content.
# This makes the Extensions → SBL menu stable across installs.
macro(_append_vmd_extension_once _line)
  string(FIND "${old_vmd_content}" "${_line}" _ext_in_old)
  string(FIND "${new_vmd_content}" "${_line}" _ext_in_new)
  if(_ext_in_old EQUAL -1 AND _ext_in_new EQUAL -1)
    string(APPEND new_vmd_content "${_line}\n")
    message(STATUS "Registered plugin extension: ${_line}")
  else()
    message(STATUS "Extension already present, skipping: ${_line}")
  endif()
endmacro()

if(EXISTS "${SBL_VMD_PLUGINS}/sbl_alphafold_dbrun")
  _append_vmd_extension_once("vmd_install_extension sbl_alphafold_dbrun sbl_alphafold_dbrun \"SBL/AlphaFold analysis\"")
endif()
if(EXISTS "${SBL_VMD_PLUGINS}/sbl_bif_chainsW_atomic")
  _append_vmd_extension_once("vmd_install_extension sbl_bif_chainsW_atomic sbl_bif_chainsW_atomic \"SBL/Interface finder\"")
endif()
if(EXISTS "${SBL_VMD_PLUGINS}/sbl_intervor_ABW_atomic")
  _append_vmd_extension_once("vmd_install_extension sbl_intervor_ABW_atomic sbl_intervor_ABW_atomic \"SBL/Interface modeler\"")
endif()
if(EXISTS "${SBL_VMD_PLUGINS}/sbl_misa")
  _append_vmd_extension_once("vmd_install_extension sbl_misa sbl_misa \"SBL/Interface comparator\"")
endif()
if(EXISTS "${SBL_VMD_PLUGINS}/sbl_kpax")
  _append_vmd_extension_once("vmd_install_extension sbl_kpax sbl_kpax \"SBL/Kpax aligner\"")
endif()
if(EXISTS "${SBL_VMD_PLUGINS}/sbl_spectraldom")
  _append_vmd_extension_once("vmd_install_extension sbl_spectraldom sbl_spectraldom \"SBL/Spectral domain finder\"")
endif()
if(EXISTS "${SBL_VMD_PLUGINS}/sbl_vorlume_pdb")
  _append_vmd_extension_once("vmd_install_extension sbl_vorlume_pdb sbl_vorlume_pdb \"SBL/Vorlume\"")
endif()
if(EXISTS "${SBL_VMD_PLUGINS}/sbl_tripeptide_loop_closure")
  _append_vmd_extension_once("vmd_install_extension sbl_tripeptide_loop_closure sbl_tripeptide_loop_closure \"SBL/Tripeptide loop closure\"")
endif()

# Append new content if any
if(NOT "${new_vmd_content}" STREQUAL "")
  string(FIND "${old_vmd_content}" "##automatically appended by the cmake script of the SBL" timestamp_exists)
  set(final_content "${old_vmd_content}")
  if(timestamp_exists EQUAL -1)
    string(APPEND final_content "\n##automatically appended by the cmake script of the SBL on ${CURRENT_TIMESTAMP}\n")
  endif()
  string(APPEND final_content "${new_vmd_content}")
  file(WRITE "${VMD_INIT_FILE}" "${final_content}")
  message(STATUS "Updated ${VMD_INIT_FILE} with new SBL VMD plugin configuration.")
else()
  message(STATUS "No new VMD configuration to append.")
endif()