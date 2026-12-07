cmake_minimum_required(VERSION 3.16)

project(sbl)

set(CMAKE_CXX_STANDARD 20)


# unary_function is required by boost and seqan, but xcode does not provide it by defaults in newer versions to enable it, set this flag : _LIBCPP_ENABLE_CXX17_REMOVED_UNARY_BINARY_FUNCTION
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -D_LIBCPP_ENABLE_CXX17_REMOVED_UNARY_BINARY_FUNCTION -DBOOST_TIMER_ENABLE_DEPRECATED")

if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
   add_compile_options(-Wno-register)
   add_compile_options(-Wno-missing-template-arg-list-after-template-kw)
endif()

# NOTE: Temporarily getting rid of messed up build output
# TODO: Fix evey warning
# if(APPLE)
#   set(CMAKE_CXX_FLAGS "-Wno-deprecated-declarations -Wno-unused-value -Wno-return-type")
# endif(APPLE)

if(NOT SBL_DIR)
  set(SBL_DIR ${CMAKE_CURRENT_SOURCE_DIR})
endif()

#i################################################################################
# Defaults: install mode and plugins
#i################################################################################
option(SBL_INSTALL "Install library headers/docs/apps into CMAKE_INSTALL_PREFIX" ON)
option(SBL_SPECIFIC_INSTALL "Only perform specific/plugin installs; skip library install" OFF)
option(SBL_DOC_ONLY "Only install documentation, skip compilation and plugins" OFF)
option(SBL_INSTALL_DOC "Install documentation trees (doc, examples, demos)" ON)
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/Modules/SBL_InstallTrackedDirectory.cmake)
option(SBL_VMD_PLUGINS "Install VMD plugins" ON)
option(SBL_PYMOL_PLUGINS "Install PyMOL plugins" ON)
option(SBL_WEB_PLUGINS "Install Web plugins" ON)
option(SBL_CHIMERAX_PLUGINS "Install ChimeraX plugins (skipped when ChimeraX is not found)" ON)
set(SBL_CHIMERAX_EXE "" CACHE FILEPATH "ChimeraX executable or .app folder (default: CHIMERAX, PATH, usual installation folders)")
set(SBL_APPLICATIONS "ON" CACHE STRING "Describes which type of applications will be compiled. Possible options are: CORE SFM CA DM TEST. If anything else that those or OFF is set, everything is compiled.")

# When SBL_DOC_ONLY is set, disable plugins and applications
if(SBL_DOC_ONLY)
  set(SBL_VMD_PLUGINS OFF)
  set(SBL_PYMOL_PLUGINS OFF)
  set(SBL_WEB_PLUGINS OFF)
  set(SBL_CHIMERAX_PLUGINS OFF)
  set(SBL_APPLICATIONS "OFF" CACHE STRING "" FORCE)
endif()

# Keep full install enabled by default; packaging always forces it on
if(SBL_PACKAGING)
  set(SBL_INSTALL ON)
endif()

# list packages in Applications
file(GLOB SBL_APPLICATIONS_CONFIGURED_PACKAGES RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/Applications" "${CMAKE_CURRENT_SOURCE_DIR}/Applications/*")


#i################################################################################
# Install the SBL: Documentation, Core, Applications, Models, Cmake
# NB: install of binaries is set in
#SBL_CreateSBLProgram.cmake
#    install(TARGETS ${program_name} DESTINATION "${CMAKE_INSTALL_PREFIX}/bin" COMPONENT apps)
#i################################################################################
if(SBL_INSTALL)

#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
# Installing Documentation
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/doc)
    if (SBL_INSTALL_DOC)
      install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/doc DESTINATION share COMPONENT doc
        PATTERN "*.tmp" EXCLUDE)
    endif()
  endif()

# xfc pattern or regex exclude a directory  when installing: see https://cmake.org/cmake/help/latest/command/string.html
# to exclude ${dir}/build directory: simply use the regex "/build" ... but not "/build/" since the trailing / may be absent

#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
# Installing packages from the Core
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
cmake_policy(SET CMP0148 NEW)
#find_package(PythonInterp 3 REQUIRED)
#find_package(PythonLibs 3 REQUIRED)
find_package(Python 3 REQUIRED COMPONENTS Interpreter Development)


#  find_package(PythonInterp)
  # nb: std install /usr/local/lib64/python3.8/site-packages/ or /usr/lib64/python3.8/site-packages
  if(DEFINED Python_VERSION_MAJOR AND DEFINED Python_VERSION_MINOR)
    set(PYTHON_INSTALL_PREFIX lib/python${Python_VERSION_MAJOR}.${Python_VERSION_MINOR}/site-packages/SBL)
  else()
    # Fallback: assume Python 3 if version components are somehow missing
    set(PYTHON_INSTALL_PREFIX lib/python3/site-packages/SBL)
  endif()
  # message("python will go into")
  # message(${PYTHON_INSTALL_PREFIX})

  # List packages in Core and install each of them
  file(GLOB SBL_CORE_CONFIGURED_PACKAGES RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/Core" "${CMAKE_CURRENT_SOURCE_DIR}/Core/*")
  foreach(dir ${SBL_CORE_CONFIGURED_PACKAGES})
    # Install include (runtime/devel only, skip in doc-only mode)
    if (NOT SBL_DOC_ONLY)
      if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/include)
        install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/include DESTINATION . COMPONENT devel)
      endif()
    endif()
    # Install doc-related trees (only when doc install is enabled)
    if (SBL_INSTALL_DOC)
      # Install src without build
      if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/src)
        install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/src DESTINATION share/doc/SBL COMPONENT doc
	  REGEX "/build" EXCLUDE)
      endif()

      # Install doc
      if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/doc)
        # the figures go once into the shared share/doc/SBL/fig (IMAGE_PATH of the Doxyfile), not into the package doc
        install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/doc DESTINATION share COMPONENT doc
          REGEX "/doc/SBL/[^/]+/fig$" EXCLUDE PATTERN "*.tmp" EXCLUDE)
      endif()
      if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/doc/SBL/${dir}/fig)
        install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/doc/SBL/${dir}/fig DESTINATION share/doc/SBL COMPONENT doc)
      endif()

      # Install examples/packName without build
      if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/examples)
        install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/examples DESTINATION share/doc/SBL COMPONENT doc)
      endif()
      if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/demos)
        # only the git-tracked files: local results of the demos are not installed
        sbl_install_tracked_directory(${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/demos share/doc/SBL doc)
      endif()
    endif()
    # Install python modules from python/SBL (without __pycache__) - runtime only
    if (NOT SBL_DOC_ONLY)
      if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/python/SBL)
        # install whole directory
        # install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/python/SBL DESTINATION ${PYTHON_INSTALL_PREFIX} COMPONENT scripts REGEX "/__pycache__" EXCLUDE)
        # conda-nov-2021: pyhon modules go into ${PYTHON_INSTALL_PREFIX}
        file(GLOB modules_py_files "${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/python/SBL/*.py")
        install(FILES ${modules_py_files} DESTINATION ${PYTHON_INSTALL_PREFIX} COMPONENT scripts)
      endif()

      # Install python scripts from Core/<dir>/scripts (if present) into bin
      if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/scripts)
        file(GLOB SBL_CORE_PY_SCRIPTS RELATIVE
             "${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/scripts"
             "${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/scripts/*py")
        foreach(f ${SBL_CORE_PY_SCRIPTS})
          install(PROGRAMS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/scripts/${f}
                  DESTINATION bin
                  PERMISSIONS OWNER_READ GROUP_READ WORLD_READ
                              OWNER_EXECUTE GROUP_EXECUTE WORLD_EXECUTE
                  COMPONENT scripts)
        endforeach()
      endif()

      if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/plugins)
        install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/plugins DESTINATION share/SBL/Core/${dir} COMPONENT plugins)
      endif()
    endif()
  endforeach()

#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
# Installing packages from the Models
# install Core: spec of the destination for the components:
# include -> devel, etc
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
  # List packages in Models and install each of them
  file(GLOB SBL_MODELS_CONFIGURED_PACKAGES RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/Models" "${CMAKE_CURRENT_SOURCE_DIR}/Models/*")
  foreach(dir ${SBL_MODELS_CONFIGURED_PACKAGES})
    if (NOT SBL_DOC_ONLY)
      if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Models/${dir}/include)
        install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Models/${dir}/include DESTINATION . COMPONENT devel)
      endif()
    endif()
    if (SBL_INSTALL_DOC)
      if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Models/${dir}/doc)
        # the figures go once into the shared share/doc/SBL/fig (IMAGE_PATH of the Doxyfile), not into the package doc
        install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Models/${dir}/doc DESTINATION share COMPONENT doc
          REGEX "/doc/SBL/[^/]+/fig$" EXCLUDE PATTERN "*.tmp" EXCLUDE)
      endif()
      if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Models/${dir}/doc/SBL/${dir}/fig)
        install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Models/${dir}/doc/SBL/${dir}/fig DESTINATION share/doc/SBL COMPONENT doc)
      endif()
    endif()
  endforeach()

#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
# Installing packages from Applications
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
  # install Applications
  foreach(dir ${SBL_APPLICATIONS_CONFIGURED_PACKAGES})
    if (SBL_INSTALL_DOC)
      # Install src without build
      if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/src)
        install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/src DESTINATION share/doc/SBL COMPONENT doc
	  REGEX "/build" EXCLUDE)
      endif()
      if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/doc)
        # the figures go once into the shared share/doc/SBL/fig (IMAGE_PATH of the Doxyfile), not into the package doc
        install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/doc DESTINATION share COMPONENT doc
          REGEX "/doc/SBL/[^/]+/fig$" EXCLUDE PATTERN "*.tmp" EXCLUDE)
      endif()
      if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/doc/SBL/${dir}/fig)
        install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/doc/SBL/${dir}/fig DESTINATION share/doc/SBL COMPONENT doc)
      endif()
      if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/examples)
        install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/examples DESTINATION share/doc/SBL COMPONENT doc)
      endif()
      if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/demos)
        # only the git-tracked files: local results of the demos are not installed
        sbl_install_tracked_directory(${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/demos share/doc/SBL doc)
      endif()
    endif()
    #  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/plugins)
    #    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/plugins DESTINATION applications/${dir})
    #  endif()

    if (NOT SBL_DOC_ONLY)
      # Install python modules from python/SBL (without __pycache__)
      if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/python)
        # install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/python/SBL DESTINATION ${PYTHON_INSTALL_PREFIX} COMPONENT scripts REGEX "/__pycache__" EXCLUDE)
        # conda-nov-2021: python modules go into ${PYTHON_INSTALL_PREFIX}
        file(GLOB modules_py_files "${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/python/SBL/*.py")
        install(FILES ${modules_py_files} DESTINATION ${PYTHON_INSTALL_PREFIX} COMPONENT scripts)      
      endif()
      # Install python scripts
      file(GLOB SBL_PYTHON_SCRIPTS RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/scripts" "${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/scripts/*py")
      foreach(f ${SBL_PYTHON_SCRIPTS})
        # install(PROGRAMS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/scripts/${f} DESTINATION ${PYTHON_INSTALL_PREFIX}  PERMISSIONS OWNER_READ GROUP_READ WORLD_READ OWNER_EXECUTE GROUP_EXECUTE WORLD_EXECUTE COMPONENT scripts)
        # conda-nov-2021: python scripts .py with .exe files
        install(PROGRAMS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/scripts/${f} DESTINATION bin    PERMISSIONS OWNER_READ GROUP_READ WORLD_READ OWNER_EXECUTE GROUP_EXECUTE WORLD_EXECUTE COMPONENT scripts)
      endforeach()

      # Install parameter files from scripts/parameters directory (e.g., Abstraqt weight files: .joblib and .txt)
      # Deployed to both bin/parameters (for direct use) and share/SBL/Applications/<pkg>/
      # (so sbl-install-plugins can re-deploy them later).
      if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/scripts/parameters)
        install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/scripts/parameters DESTINATION bin COMPONENT scripts)
        install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/scripts/parameters DESTINATION share/SBL/Applications/${dir} COMPONENT plugins)
      endif()

      if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/plugins)
        install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/plugins DESTINATION share/SBL/Applications/${dir} COMPONENT plugins)
      endif()

      # xfc: no need to install the exe since the install directive is issues in create_sbl_application, during the recurssive include of CMakeLists.txt
      # # https://cmake.org/cmake/help/latest/variable/CMAKE_CURRENT_BINARY_DIR.html
      if (EXISTS ${CMAKE_CURRENT_BINARY_DIR}/Applications/${dir}/src/${dir})
        #install(PROGRAMS "${CMAKE_CURRENT_BINARY_DIR}/Applications/${dir}/src/${dir}/*.exe" DESTINATION bin COMPONENT apps)
        file(GLOB SBL_APPS_EXE RELATIVE "${CMAKE_CURRENT_BINARY_DIR}/Applications/${dir}/src/${dir}" "${CMAKE_CURRENT_BINARY_DIR}/Applications/${dir}/src/${dir}/*.exe")
        foreach(f ${SBL_APPS_EXE})
	      install(PROGRAMS ${CMAKE_CURRENT_BINARY_DIR}/Applications/${dir}/src/${dir}/${f} DESTINATION bin PERMISSIONS OWNER_READ GROUP_READ WORLD_READ OWNER_EXECUTE GROUP_EXECUTE WORLD_EXECUTE COMPONENT apps)
        endforeach()
      endif()
    endif()
  endforeach() # Application packages

  if (NOT SBL_DOC_ONLY)
    if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/AutoCLIP/web_plugins_launcher)
      install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/AutoCLIP/web_plugins_launcher DESTINATION share/SBL/Applications/AutoCLIP COMPONENT plugins)
    endif()

    if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/AutoCLIP/template_files)
      install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/AutoCLIP/template_files DESTINATION share/SBL/Applications/AutoCLIP COMPONENT plugins)
    endif()

    # Install general python modules
    # for cpack -devel: knows the component python belongs to devel
    if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/python)
      # install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/python/SBL DESTINATION ${PYTHON_INSTALL_PREFIX} COMPONENT scripts)
      # conda-nov-2021: python modules go into ${PYTHON_INSTALL_PREFIX}
      file(GLOB modules_py_files "${CMAKE_CURRENT_SOURCE_DIR}/python/SBL/*.py")
      install(FILES ${modules_py_files} DESTINATION ${PYTHON_INSTALL_PREFIX} COMPONENT scripts)     
    endif()

    # Helper CLI to install plugins after binary distribution install
    if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/scripts/sbl_install_plugins.py)
      install(PROGRAMS ${CMAKE_CURRENT_SOURCE_DIR}/scripts/sbl_install_plugins.py DESTINATION bin RENAME sbl-install-plugins COMPONENT scripts)
    endif()

    # Helper CLI to bootstrap and launch the web plugins dashboard
    if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/scripts/sbl_web_plugins_launcher.py)
      install(PROGRAMS ${CMAKE_CURRENT_SOURCE_DIR}/scripts/sbl_web_plugins_launcher.py DESTINATION bin RENAME sbl-web-plugins-launcher COMPONENT scripts)
    endif()
  endif()

# Installing CMake files for developers
# Nb: share/SBL imposes  "../../SBL/cmake/Modules" in Doxyfile / EXAMPLE_PATH
# Since the directories are
# sbl-doc/share/doc/SBL/Doxyfile and sbl-doc/share/SBL/cmake/Modules
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
  install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/cmake DESTINATION share/SBL COMPONENT devel)


endif() # if(SBL_INSTALL)

#i################################################################################
# Installing VMD Plugins
#i################################################################################
if ( SBL_VMD_PLUGINS )
  install(CODE "execute_process(COMMAND ${CMAKE_COMMAND}
        -DWIN32=${WIN32}
        -DWIN64=${WIN64}
        -DSBL_DIR=${CMAKE_CURRENT_SOURCE_DIR}
        -DSBL_VMD_PLUGINS=${SBL_VMD_PLUGINS}
        -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/Modules/SBL_InstallVMDPlugins.cmake)" COMPONENT vmd-plugins)
endif()

if ( SBL_PYMOL_PLUGINS )
  install(CODE "execute_process(COMMAND ${CMAKE_COMMAND}
        -DWIN32=${WIN32}
        -DWIN64=${WIN64}
        -DSBL_DIR=${CMAKE_CURRENT_SOURCE_DIR}
        -DSBL_PYMOL_PLUGINS=${SBL_PYMOL_PLUGINS}
        -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/Modules/SBL_InstallPymolPlugins.cmake)" COMPONENT pymol-plugins)
endif()

if ( SBL_WEB_PLUGINS )
  install(CODE "execute_process(COMMAND ${CMAKE_COMMAND}
        -DWIN32=${WIN32}
        -DWIN64=${WIN64}
        -DSBL_DIR=${CMAKE_CURRENT_SOURCE_DIR}
        -DSBL_WEB_PLUGINS=${SBL_WEB_PLUGINS}
        -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/Modules/SBL_InstallWebPlugins.cmake)" COMPONENT web-plugins)
endif()

if ( SBL_CHIMERAX_PLUGINS )
  install(CODE "execute_process(COMMAND ${CMAKE_COMMAND}
        -DSBL_DIR=${CMAKE_CURRENT_SOURCE_DIR}
        -DSBL_PYTHON_EXECUTABLE=${Python_EXECUTABLE}
        \"-DSBL_CHIMERAX_EXE=${SBL_CHIMERAX_EXE}\"
        -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/Modules/SBL_InstallChimeraXPlugins.cmake)" COMPONENT chimerax-plugins)
endif()




#i################################################################################
# cpack section: generation of tar.gz, zip, rpm for the moment#
# https://cmake.org/cmake/help/v3.7/manual/cmake-modules.7.html
# https://nebula-graph.io/posts/packaging-with-cpack-in-nebula-graph/
# https://svn.alcf.anl.gov/repos/libs/HDF5/config/cmake/CPack.cmake
# todos: check paths + how come -apps not created???
# https://cmake.org/cmake/help/v3.17/cpack_gen/rpm.html#cpack_gen:CPack%20RPM%20Generator
#
# cpack -G RPM
#
#i################################################################################

include(InstallRequiredSystemLibraries)
if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/VERSION)
   file (STRINGS ${CMAKE_CURRENT_SOURCE_DIR}/VERSION CPACK_PACKAGE_VERSION)
else()
   set(CPACK_PACKAGE_VERSION "1.0.0")
endif()

set(CPACK_PACKAGE_NAME "sbl") # package name, used below
set(CPACK_PACKAGE_VENDOR "Inria")
set(CPACK_PACKAGE_URL "https://sbl.inria.fr")
set(CPACK_PACKAGE_DESCRIPTION "The Structurual Bioinformatics Library by Inria")
set(CPACK_PACKAGE_SUMMARY "C++ header-only API for structural bioinformatics.")

# Nb: nameing of cpack commands: cpack_debian_XXX_package_depends
# Nb: the mapping is defined by the install() above

# ??? cpack -DCPACK_PACKAGING_INSTALL_PREFIX=/opt -G RPM

# debian/rpm: dependencies for package PACKNAME-XXX ie sbl-devel
# https://cmake.org/cmake/help/v3.7/module/CPackRPM.html


# Package prefixes for relocation
# See https://cmake.org/cmake/help/v3.17/cpack_gen/rpm.html#cpack_gen:CPack%20RPM%20Generator
# The terminology is confusing: these are relocatable paths and not relocation paths
# That is files installed that contain such a path are recognized as relocatable
# and can be so using rpm -i first.rpm second.rpm --prefix=/my/target/path (the relocation path!)

#set(CPACK_PACKAGING_INSTALL_PREFIX "/usr") # default value for all relocation paths
set(CPACK_RPM_PACKAGE_RELOCATABLE True) 
# By default, binaires are installed in /usr/bin, with bin specified in the install() targets. Thus, the relocatable path is /usr
set(CPACK_RPM_APPS_PACKAGE_PREFIX "/usr") # nb: for relocatable package
# By default, python modules/scripts installed in /usr/${PYTHON_INSTALL_PREFIX}. Whence the relocate path /usr
set(CPACK_RPM_SCRIPTS_PACKAGE_PREFIX "/usr")
#set(CPACK_RPM_DEVEL_PACKAGE_PREFIX "/usr/local/SBL")
#set(CPACK_RPM_RELOCATION_PATHS "${CPACK_RPM_APPS_PACKAGE_PREFIX}" "${CPACK_RPM_SCRIPTS_PACKAGE_PREFIX}")

# To be installed as follows
# sudo rpm -i sbl-1.4.2041-Linux-scripts.rpm sbl-1.4.2041-Linux-apps.rpm --prefix=$HOME/itest
# NB1: rpm uses .rpm.lock (/var/lib/rpm/.rpm.lock) to prevent RPM database corruption. whence the sudo.
# NB2: the apps contains build-id infos (debugging info) on how the package was build. see also  /usr/lib/.build-id

set(CPACK_COMPONENTS_ALL "scripts;apps")

set(CPACK_RPM_DEVEL_PACKAGE_REQUIRES "boost-devel, CGAL-devel, gmp-devel, mpfr-devel, eigen3-devel, seqan-devel, rapidxml-devel, gromacs-devel, lpsolve, coin-or-Ipopt-devel, flann-devel")
#set(CPACK_RPM_DOC_PACKAGE_REQUIRES "sbl-devel")
#set(CPACK_RPM_APPS_PACKAGE_REQUIRES "sbl-devel")
# Many scripts require executables, whence the dependency
set(CPACK_RPM_SCRIPTS_PACKAGE_REQUIRES "sbl-apps") 

set(CPACK_DEBIAN_DEVEL_PACKAGE_DEPENDS "libboost-dev, libcgal-dev, libgmp-dev, libmpfr-dev, libeigen3-dev, seqan-dev, librapidxml-dev, gromacs-dev, lp-solve, coinor-libipopt-dev, libflann-dev")
# set(CPACK_DEBIAN_DOC_PACKAGE_DEPENDS "sbl-devel")
# set(CPACK_DEBIAN_APPS_PACKAGE_DEPENDS "sbl-devel")
set(CPACK_DEBIAN_SCRIPTS_PACKAGE_DEPENDS "sbl-apps")

# todo: move into Info section above
set(CPACK_PACKAGE_GROUP "Development/Tools/Other")
set(CPACK_PACKAGE_CONTACT "sbl-contact@inria.fr")

# The native software paxr for archiving cannot handle long file names.
# We change it to gnutar but it is less portable
set(CPACK_DEBIAN_ARCHIVE_TYPE "gnutar")

#set(CPACK_GENERATOR "RPM" "DEB" "ZIP" "TGZ")
set(CPACK_GENERATOR "RPM")

set(CPACK_COMPONENTS_GROUPING ONE_PER_GROUP)
set(CPACK_RPM_COMPONENT_INSTALL ON)

include(CPack)
# component apps belongs to the group apps
# nb: one install to a component, not  a group!
#cpack_add_component(apps DISPLAY_NAME "APPS" DESCRIPTION "Component for apps" GROUP appsg)
#cpack_add_component_group(appsg)


#i################################################################################
# Generation of applications
# Running
#  cmake .. -DSBL_APPLICATIONS=XXX
# string XXX
# Nb: ON adds all directories containing src/*cpp files
#i################################################################################

if (NOT SBL_APPLICATIONS STREQUAL "OFF")
  if(SBL_APPLICATIONS STREQUAL "CORE")
    file(GLOB APPLICATIONS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/Core/*")
  elseif(SBL_APPLICATIONS STREQUAL "SFM")
    file(GLOB APPLICATIONS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/Applications/Space_filling_model*")
  elseif(SBL_APPLICATIONS STREQUAL "CA")
    file(GLOB APPLICATIONS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/Applications/Landscape_explorer")
    file(GLOB APPLICATIONS_DIR_ADD "${CMAKE_CURRENT_SOURCE_DIR}/Applications/Conformational_ensemble*")
    list(APPEND APPLICATIONS_DIR ${APPLICATIONS_DIR_ADD})
    file(GLOB APPLICATIONS_DIR_ADD "${CMAKE_CURRENT_SOURCE_DIR}/Applications/Energy_landscape*")
    list(APPEND APPLICATIONS_DIR ${APPLICATIONS_DIR_ADD})
    file(GLOB APPLICATIONS_DIR_ADD "${CMAKE_CURRENT_SOURCE_DIR}/Applications/Transition_graph_of_energy_landscape_builders")
    list(APPEND APPLICATIONS_DIR ${APPLICATIONS_DIR_ADD})
  elseif(SBL_APPLICATIONS STREQUAL "DM")
    file(GLOB APPLICATIONS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/Applications/Random_generation")
  elseif(SBL_APPLICATIONS STREQUAL "TEST")
    file(GLOB APPLICATIONS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/Applications/Energy_landscape_analysis")
    #file(GLOB APPLICATIONS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/Applications/Space_filling_model_surface_volume")
  else()
    file(GLOB APPLICATIONS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/Applications/*")
    file(GLOB APPLICATIONS_DIR_ADD "${CMAKE_CURRENT_SOURCE_DIR}/Core/*")
    list(APPEND APPLICATIONS_DIR ${APPLICATIONS_DIR_ADD})
  endif()

#include CMakeLists.txt
foreach(dir ${APPLICATIONS_DIR})
  file(GLOB REL_DIR RELATIVE "${dir}/src" "${dir}/src/*")
  message(${dir})
  if(EXISTS ${dir}/src/${REL_DIR}/CMakeLists.txt)
      add_subdirectory(${dir}/src/${REL_DIR})
    endif()
endforeach()

endif()

#-------------------------------------------------#
#                            Generation of tests  #
#-------------------------------------------------#

set(SBL_UNIT_TESTS "OFF" CACHE BOOL "Describes whether the unit tests are compiled (ON) or not (OFF).")
set(SBL_INTEGRATION_TESTS "OFF" CACHE BOOL "Describes whether the integration tests are compiled (ON) or not (OFF). These integration tests execute the examples.")
set(SBL_PYTHON_TESTS "OFF" CACHE BOOL "Enable discovery and execution of Python pytest suites under Core/*/python/tests and Applications/*/python/tests.")

if(SBL_UNIT_TESTS)
  include(CTest)
  enable_testing()

  file(GLOB TESTS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/Core/*")

  foreach(dir ${TESTS_DIR})
    if (EXISTS ${dir}/tests/CMakeLists.txt)
      add_subdirectory(${dir}/tests/)
    endif()
  endforeach()

endif()

if(SBL_INTEGRATION_TESTS)
  include(CTest)
  enable_testing()

  file(GLOB TESTS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/Core/*")

  foreach(dir ${TESTS_DIR})
    if (EXISTS ${dir}/examples/CMakeLists.txt)
      add_subdirectory(${dir}/examples/)
    endif()
  endforeach()


endif()

#-------------------------------------------------------#

# uninstall target
configure_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/Modules/SBLUninstall.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/SBLUninstall.cmake"
    IMMEDIATE @ONLY)

add_custom_target(uninstall
    COMMAND ${CMAKE_COMMAND} -P ${CMAKE_CURRENT_BINARY_DIR}/SBLUninstall.cmake)

#-------------------------------------------------------#
#                Python (pytest) tests toggle           #
#-------------------------------------------------------#
if(SBL_PYTHON_TESTS)
  include(CTest)
  enable_testing()

  # Ensure a Python interpreter is available for running pytest
  find_package(Python 3 REQUIRED COMPONENTS Interpreter)

  # Core python tests
  file(GLOB SBL_CORE_PKGS RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/Core" "${CMAKE_CURRENT_SOURCE_DIR}/Core/*")
  foreach(core_pkg ${SBL_CORE_PKGS})
    set(_core_pytest_dir "${CMAKE_CURRENT_SOURCE_DIR}/Core/${core_pkg}/python/tests")
    if (IS_DIRECTORY "${_core_pytest_dir}")
      file(GLOB _core_pytests "${_core_pytest_dir}/test_*.py")
      if(_core_pytests)
        set(_tname "py-core-${core_pkg}")
        add_test(NAME ${_tname}
                 COMMAND ${Python_EXECUTABLE} -m pytest -q "${_core_pytest_dir}")
        # Add source python paths so tests can import SBL modules from source tree
        set_tests_properties(${_tname} PROPERTIES
          WORKING_DIRECTORY "${_core_pytest_dir}"
          ENVIRONMENT "PYTEST_DISABLE_PLUGIN_AUTOLOAD=1;PYTHONPATH=${CMAKE_CURRENT_SOURCE_DIR}/python:${CMAKE_CURRENT_SOURCE_DIR}/Core/${core_pkg}/python:$ENV{PYTHONPATH}")
      endif()
    endif()
  endforeach()

  # Applications python tests
  file(GLOB SBL_APP_PKGS RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/Applications" "${CMAKE_CURRENT_SOURCE_DIR}/Applications/*")
  foreach(app_pkg ${SBL_APP_PKGS})
    set(_app_pytest_dir "${CMAKE_CURRENT_SOURCE_DIR}/Applications/${app_pkg}/python/tests")
    if (IS_DIRECTORY "${_app_pytest_dir}")
      file(GLOB _app_pytests "${_app_pytest_dir}/test_*.py")
      if(_app_pytests)
        set(_tname "py-app-${app_pkg}")
        add_test(NAME ${_tname}
                 COMMAND ${Python_EXECUTABLE} -m pytest -q "${_app_pytest_dir}")
        set_tests_properties(${_tname} PROPERTIES
          WORKING_DIRECTORY "${_app_pytest_dir}"
          ENVIRONMENT "PYTEST_DISABLE_PLUGIN_AUTOLOAD=1;PYTHONPATH=${CMAKE_CURRENT_SOURCE_DIR}/python:${CMAKE_CURRENT_SOURCE_DIR}/Applications/${app_pkg}/python:$ENV{PYTHONPATH}")
      endif()
    endif()
  endforeach()

  # Convenience target to run only Python tests via: cmake --build . --target python-tests
  add_custom_target(python-tests
    COMMAND ${CMAKE_CTEST_COMMAND} -R "^py-(core|app)-" --output-on-failure
    USES_TERMINAL)
endif()
