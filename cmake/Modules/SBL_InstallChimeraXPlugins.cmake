# Install the SBL ChimeraX plugins into the ChimeraX Tools > SBL menu.
#
# Run with cmake -P (see CMakeLists.txt). Each archive
# <package>/plugins/step3_generated_code/chimerax.tar.gz is extracted into
# ${SBL_CHIMERAX_PREFIX}/<package> (default: $HOME/sblchimeraxplugins) and installed with
# ChimeraX's 'devel install' by Applications/AutoCLIP/scripts/sbl-chimerax-plugin-install.py.
# The current environment is recorded in the plugins (--capture-env), so that they find the
# SBL programs even when ChimeraX is started from the Dock or a desktop launcher.
#
# Inputs:
#   SBL_DIR                SBL source tree
#   SBL_PYTHON_EXECUTABLE  Python interpreter running the helper script
#   SBL_CHIMERAX_EXE       optional ChimeraX executable or .app folder
#                          (default: CHIMERAX, PATH, usual installation folders)
#   SBL_CHIMERAX_PREFIX    optional extraction folder
#
# The step is skipped, without failing the installation, when ChimeraX is not found or
# during a conda/pixi package build.

if(DEFINED ENV{CONDA_BUILD})
  message(STATUS "Package build: skipping the ChimeraX plugins (run sbl-install-plugins --chimerax after installing the package).")
  return()
endif()

set(_helper "${SBL_DIR}/Applications/AutoCLIP/scripts/sbl-chimerax-plugin-install.py")
if(NOT EXISTS "${_helper}")
  message(WARNING "ChimeraX plugins: ${_helper} not found; skipping.")
  return()
endif()

if(NOT SBL_PYTHON_EXECUTABLE)
  message(WARNING "ChimeraX plugins: no Python interpreter given; skipping.")
  return()
endif()

set(_chimerax_args "")
if(SBL_CHIMERAX_EXE)
  list(APPEND _chimerax_args --chimerax "${SBL_CHIMERAX_EXE}")
endif()

execute_process(
  COMMAND "${SBL_PYTHON_EXECUTABLE}" "${_helper}" --locate ${_chimerax_args}
  OUTPUT_VARIABLE _chimerax
  ERROR_VARIABLE _locate_error
  RESULT_VARIABLE _locate_rc
  OUTPUT_STRIP_TRAILING_WHITESPACE)
if(NOT _locate_rc EQUAL 0 OR _chimerax STREQUAL "")
  message(STATUS "ChimeraX not found; skipping the ChimeraX plugins "
                 "(reconfigure with -DSBL_CHIMERAX_EXE=<ChimeraX executable or .app> to give its location).")
  return()
endif()
message(STATUS "Installing ChimeraX plugins with ${_chimerax}...")

if(SBL_CHIMERAX_PREFIX)
  set(_prefix "${SBL_CHIMERAX_PREFIX}")
else()
  set(_prefix "$ENV{HOME}/sblchimeraxplugins")
endif()

file(GLOB _archives
  "${SBL_DIR}/Applications/*/plugins/step3_generated_code/chimerax.tar.gz"
  "${SBL_DIR}/Core/*/plugins/step3_generated_code/chimerax.tar.gz")
list(SORT _archives)
if(NOT _archives)
  message(STATUS "No ChimeraX plugin archive found; nothing to install.")
  return()
endif()

set(_installed "")
set(_failed "")
foreach(_archive ${_archives})
  # <package>/plugins/step3_generated_code/chimerax.tar.gz -> <package>
  get_filename_component(_package_dir "${_archive}" DIRECTORY)
  get_filename_component(_package_dir "${_package_dir}" DIRECTORY)
  get_filename_component(_package_dir "${_package_dir}" DIRECTORY)
  get_filename_component(_package "${_package_dir}" NAME)

  # Start from a clean folder, so that files removed from the archive do not linger
  set(_dest "${_prefix}/${_package}")
  if(EXISTS "${_dest}")
    file(REMOVE_RECURSE "${_dest}")
  endif()

  message(STATUS "Installing ChimeraX plugin of ${_package}...")
  execute_process(
    COMMAND "${SBL_PYTHON_EXECUTABLE}" "${_helper}" "${_archive}"
            --dest "${_dest}" --capture-env --chimerax "${_chimerax}"
    RESULT_VARIABLE _rc)
  if(_rc EQUAL 0)
    list(APPEND _installed "${_package}")
  else()
    message(WARNING "Installation of the ChimeraX plugin of ${_package} failed (exit ${_rc}).")
    list(APPEND _failed "${_package}")
  endif()
endforeach()

string(REPLACE ";" ", " _installed "${_installed}")
message(STATUS "ChimeraX plugins installed: ${_installed}")
if(_failed)
  string(REPLACE ";" ", " _failed "${_failed}")
  message(STATUS "ChimeraX plugins that failed: ${_failed}")
endif()
message(STATUS "Restart ChimeraX and open them from Tools > SBL.")
