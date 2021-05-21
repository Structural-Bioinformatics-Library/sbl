project(sbl)

cmake_minimum_required(VERSION 2.6)

if(NOT SBL_DIR)
  set(SBL_DIR ${CMAKE_CURRENT_SOURCE_DIR})
endif()

#i################################################################################
# Checking if there is something specific to install
#i################################################################################

if(NOT SBL_INSTALL)
  if(SBL_VMD_PLUGINS)
    set(SBL_INSTALL OFF)
    set(SBL_SPECIFIC_INSTALL ON)
  endif()
  if(SBL_PYMOL_PLUGINS)
    set(SBL_INSTALL OFF)
    set(SBL_SPECIFIC_INSTALL ON)
  endif()
  if(SBL_DOWNLOAD_PROGRAMS_LINUX)
    set(SBL_INSTALL OFF)
    set(SBL_SPECIFIC_INSTALL ON)
  endif()
  if(SBL_DOWNLOAD_PROGRAMS_MACOS)
    set(SBL_INSTALL OFF)
    set(SBL_SPECIFIC_INSTALL ON)
  endif()
endif()

if(NOT SBL_SPECIFIC_INSTALL)
  set(SBL_INSTALL ON)
endif()

if(SBL_PACKAGING)
  set(SBL_INSTALL ON)
endif()

# list packages in Applications
file(GLOB SBL_APPLICATIONS_CONFIGURED_PACKAGES RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/Applications" "${CMAKE_CURRENT_SOURCE_DIR}/Applications/*")


#i################################################################################
# Install the SBL: Documentation, Core, Applications, Models, ESBTL, Cmake
# NB: install of binaries is set in
#SBL_CreateSBLProgram.cmake
#    install(TARGETS ${program_name} DESTINATION "${CMAKE_INSTALL_PREFIX}/bin" COMPONENT apps)
#i################################################################################
if(SBL_INSTALL)

# Installing Documentation                
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/doc) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/doc DESTINATION share COMPONENT doc)
  endif()

# xfc pattern or regex exclude a directory  when installing: see https://cmake.org/cmake/help/latest/command/string.html
# to exclude ${dir}/build directory: simply use the regex "/build" ... but not "/build/" since the trailing / may be absent

# Installing packages from the Core   
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
  find_package(PythonInterp)
  # nb: std install /usr/local/lib64/python3.8/site-packages/ or /usr/lib64/python3.8/site-packages
  set(PYTHON_INSTALL_PREFIX lib/python${PYTHON_VERSION_MAJOR}.${PYTHON_VERSION_MINOR}/site-packages/SBL)
  # message("python will go into")
  # message(${PYTHON_INSTALL_PREFIX})

  # List packages in Core and install each of them
  file(GLOB SBL_CORE_CONFIGURED_PACKAGES RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/Core" "${CMAKE_CURRENT_SOURCE_DIR}/Core/*")
  foreach(dir ${SBL_CORE_CONFIGURED_PACKAGES})
    # Install include
    if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/include) 
      install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/include DESTINATION . COMPONENT devel)
    endif()
    # Install src without build
    if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/src) 
      install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/src DESTINATION share/doc/SBL COMPONENT doc
	REGEX "/build" EXCLUDE)
    endif()

    # Install doc
    if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/doc) 
      install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/doc DESTINATION share COMPONENT doc)
    endif()
    if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/doc/SBL/${dir}/fig) 
      install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/doc/SBL/${dir}/fig DESTINATION share/doc/SBL COMPONENT doc)
    endif()
    
    # Install examples/packName without build
    if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/examples) 
      install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/examples DESTINATION share/doc/SBL COMPONENT doc
	REGEX "/build" EXCLUDE
	REGEX "/CMakeFiles" EXCLUDE)
    endif() 
     if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/demos) 
      install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/demos DESTINATION share/doc/SBL COMPONENT doc)
    endif()
    # Install python/SBL without __pycache__
    if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/python/SBL) 
      install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Core/${dir}/python/SBL DESTINATION ${PYTHON_INSTALL_PREFIX} COMPONENT scripts
	REGEX "/__pycache__" EXCLUDE)
    endif()
  endforeach()

# Installing packages from the Models
# install Core: spec of the destination for the components:
# include -> devel, etc
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
  # List packages in Models and install each of them
  file(GLOB SBL_MODELS_CONFIGURED_PACKAGES RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/Models" "${CMAKE_CURRENT_SOURCE_DIR}/Models/*")
  foreach(dir ${SBL_MODELS_CONFIGURED_PACKAGES})
    if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Models/${dir}/include) 
      install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Models/${dir}/include DESTINATION . COMPONENT devel)
    endif()
    if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Models/${dir}/doc) 
      install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Models/${dir}/doc DESTINATION share COMPONENT doc)
    endif()
    if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Models/${dir}/doc/SBL/${dir}/fig) 
      install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Models/${dir}/doc/SBL/${dir}/fig DESTINATION share/doc/SBL COMPONENT doc)
    endif()
  endforeach()


# Installing packages from Applications
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
  # install Applications
  foreach(dir ${SBL_APPLICATIONS_CONFIGURED_PACKAGES})
    # Install src without build
    if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/src) 
      install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/src DESTINATION share/doc/SBL COMPONENT doc
	REGEX "/build" EXCLUDE)
    endif()
    if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/doc) 
      install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/doc DESTINATION share COMPONENT doc)
    endif()
    if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/doc/SBL/${dir}/fig) 
      install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/doc/SBL/${dir}/fig DESTINATION share/doc/SBL COMPONENT doc)
    endif()
    if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/examples) 
      install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/examples DESTINATION share/doc/SBL COMPONENT doc
	REGEX "/build" EXCLUDE
	REGEX "/CMakeFiles" EXCLUDE)
    endif()
    if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/demos) 
      install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/demos DESTINATION share/doc/SBL COMPONENT doc)
    endif()
    #  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/plugins) 
    #    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/plugins DESTINATION applications/${dir})
    #  endif()

    if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/python) 
      install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/python/SBL DESTINATION ${PYTHON_INSTALL_PREFIX} COMPONENT scripts
	REGEX "/__pycache__" EXCLUDE)
    endif()
    file(GLOB SBL_PYTHON_SCRIPTS RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/scripts" "${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/scripts/*py")
    foreach(f ${SBL_PYTHON_SCRIPTS})
      install(PROGRAMS ${CMAKE_CURRENT_SOURCE_DIR}/Applications/${dir}/scripts/${f} DESTINATION ${PYTHON_INSTALL_PREFIX}  PERMISSIONS OWNER_READ GROUP_READ WORLD_READ OWNER_EXECUTE GROUP_EXECUTE WORLD_EXECUTE COMPONENT scripts)
    endforeach()
    
    # xfc: no need to install the exe since the install directive is issues in create_sbl_application, during the recurssive include of CMakeLists.txt
    # # xfc-tom: CMAKE_CURRENT_SOURCE_DIR CMAKE_CURRENT_BINRARY_DIR
    # # https://cmake.org/cmake/help/latest/variable/CMAKE_CURRENT_BINARY_DIR.html
    if (EXISTS ${CMAKE_CURRENT_BINARY_DIR}/Applications/${dir}/src/${dir})
      #install(PROGRAMS "${CMAKE_CURRENT_BINARY_DIR}/Applications/${dir}/src/${dir}/*.exe" DESTINATION bin COMPONENT apps)
      file(GLOB SBL_APPS_EXE RELATIVE "${CMAKE_CURRENT_BINARY_DIR}/Applications/${dir}/src/${dir}" "${CMAKE_CURRENT_BINARY_DIR}/Applications/${dir}/src/${dir}/*.exe")
      foreach(f ${SBL_APPS_EXE})
    	install(PROGRAMS ${CMAKE_CURRENT_BINARY_DIR}/Applications/${dir}/src/${dir}/${f} DESTINATION bin PERMISSIONS OWNER_READ GROUP_READ WORLD_READ OWNER_EXECUTE GROUP_EXECUTE WORLD_EXECUTE COMPONENT apps)
      endforeach()
    endif()
  endforeach() # Application packages

  #install in python3.4
  # for cpack -devel: knows the component python belongs to devel
  if (EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/python) 
    install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/python/SBL DESTINATION ${PYTHON_INSTALL_PREFIX} COMPONENT scripts)
  endif()



# Installing Third party libraries delivered with the SBL
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
  #get last version of ESBTL
  file(GLOB ESBTL_VERSIONS_DIRECTORIES "${CMAKE_CURRENT_SOURCE_DIR}/Third_party_libraries/ESBTL/*")

  # install(DIRECTORY ${ESBTL_VERSIONS_DIRECTORIES}/include DESTINATION . COMPONENT devel)
  install(DIRECTORY ${ESBTL_VERSIONS_DIRECTORIES}/include DESTINATION "${CMAKE_INSTALL_PREFIX}" COMPONENT devel)

# Installing CMake files for developers
#ii#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#-#
  # install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/cmake DESTINATION share/SBL COMPONENT devel)
  install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/cmake DESTINATION "${CMAKE_INSTALL_PREFIX}/share/SBL" COMPONENT devel)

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
  
# if(SBL_DOWNLOAD_PROGRAMS_LINUX)
#   set(DOWNLOAD_LIST "sbl-intervor-linux-64.tgz" "sbl-bif-linux-64.tgz" "sbl-ballcovor-linux-64.tgz" "sbl-vorlume-linux-64.tgz" "sbl-vorshell-bp-linux-64.tgz" "sbl-compatch-linux-64.tgz" "sbl-conf-ensemble-analysis-linux-64.tgz" "sbl-conf-ensemble-comparison-linux-64.tgz" "sbl-tg-builder-linux-64.tgz" "sbl-energy-landscape-analysis-linux-64.tgz" "sbl-energy-landscape-comparison-linux-64.tgz" "sbl-landexp-linux-64.tgz" "sbl-apurva-linux-64.tgz" "sbl-cluster-linux-64.tgz" "sbl-emd-linux-64.tgz" "sbl-quencher-linux-64.tgz" "sbl-lrmsd-linux-64.tgz" "sbl-Morse-theory-based-analyzer-linux-64.tgz" "sbl-align-point-clouds-3-linux-64.tgz" "sbl-d-family-matching-linux-64.tgz" "sbl-energy-linux-64.tgz" "sbl-coordinates-file-converter-linux-64.tgz")
  
# elseif(SBL_DOWNLOAD_PROGRAMS_MACOS)
#   set(DOWNLOAD_LIST "sbl-intervor-macos.tgz" "sbl-bif-macos.tgz" "sbl-ballcovor-macos.tgz" "sbl-vorlume-macos.tgz" "sbl-vorshell-bp-macos.tgz" "sbl-compatch-macos.tgz" "sbl-conf-ensemble-analysis-macos.tgz" "sbl-conf-ensemble-comparison-macos.tgz" "sbl-tg-builder-macos.tgz" "sbl-energy-landscape-analysis-macos.tgz" "sbl-energy-landscape-comparison-macos.tgz" "sbl-landexp-macos.tgz" "sbl-apurva-macos.tgz" "sbl-cluster-macos.tgz" "sbl-emd-macos.tgz" "sbl-lrmsd-macos.tgz" "sbl-quencher-macos.tgz" "sbl-Morse-theory-based-analyzer-macos.tgz" "sbl-align-point-clouds-3-macos.tgz" "sbl-d-family-matching-macos.tgz" "sbl-energy-macos.tgz" "sbl-coordinates-file-converter-macos.tgz")
# endif()

# if(SBL_DOWNLOAD_PROGRAMS_LINUX OR SBL_DOWNLOAD_PROGRAMS_MACOS)
#   foreach(application_archive ${DOWNLOAD_LIST})
#     string(REPLACE ".tgz" "" application_dir ${application_archive})
#     #Write a cmake file for downloading and untar the archive
#     # xfc: replacted install(FILES by install(PROGRAMS
#     file(WRITE ${CMAKE_CURRENT_BINARY_DIR}/download_${application_archive}.cmake "file(DOWNLOAD \"http://sbl.inria.fr/applications/${application_archive}\" \"${CMAKE_CURRENT_BINARY_DIR}/${application_archive}\")\n execute_process(COMMAND ${CMAKE_COMMAND} -E tar xzf \"${CMAKE_CURRENT_BINARY_DIR}/${application_archive}\")\n file(GLOB sbl_programs \"${CMAKE_CURRENT_BINARY_DIR}/${application_dir}/*\")\n foreach(sbl_program ${sbl_programs})\n install(PROGRAMS ${sbl_program} DESTINATION bin)\n endforeach()")
    
#     #Add the commands
#     add_custom_command(OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/${application_archive}" COMMAND ${CMAKE_COMMAND} -P ${CMAKE_CURRENT_BINARY_DIR}/download_${application_archive}.cmake COMMENT "Downloading ${application_archive}")
    
#     #Create the make target
#     add_custom_target(${application_dir} ALL DEPENDS "${CMAKE_CURRENT_BINARY_DIR}/${application_archive}")
    
#     # install(DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${application_dir}/bin DESTINATION . FILE_PERMISSIONS WORLD_READ OWNER_EXECUTE GROUP_EXECUTE WORLD_EXECUTE COMPONENT apps)
#     install(DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/${application_dir}/bin DESTINATION "${CMAKE_INSTALL_PREFIX}" FILE_PERMISSIONS WORLD_READ OWNER_EXECUTE GROUP_EXECUTE WORLD_EXECUTE COMPONENT apps)
#   endforeach()
# endif()


#i################################################################################
# cpack section: generation of tar.gz, zip, rpm for the moment#
# https://cmake.org/cmake/help/v3.7/manual/cmake-modules.7.html
# https://nebula-graph.io/posts/packaging-with-cpack-in-nebula-graph/
# https://svn.alcf.anl.gov/repos/libs/HDF5/config/cmake/CPack.cmake
# todos: check paths + how come -apps not created???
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
set(CPACK_RPM_PACKAGE_RELOCATABLE ON) # xfc
set(CPACK_INSTALL_PREFIX "/usr/share") # xfc
set(CPACK_RPM_APPS_PACKAGE_PREFIX "/usr/bin") # nb: for relocatable package
#set(CPACK_RPM_DEVEL_PACKAGE_PREFIX "/usr/local/SBL") 
set(CPACK_RPM_SCRIPTS_PACKAGE_PREFIX "lib/python${PYTHON_VERSION_MAJOR}.${PYTHON_VERSION_MINOR}/site-packages/SBL")# add /?


set(CPACK_RPM_DEVEL_PACKAGE_REQUIRES "boost-devel, CGAL-devel, gmp-devel, mpfr-devel, eigen3-devel, seqan-devel, rapidxml-devel, gromacs-devel, lpsolve, coin-or-Ipopt-devel, flann-devel")
set(CPACK_RPM_DOC_PACKAGE_REQUIRES "sbl-devel")
set(CPACK_RPM_APPS_PACKAGE_REQUIRES "sbl-devel")
set(CPACK_RPM_SCRIPTS_PACKAGE_REQUIRES "sbl-apps")  # creates sbl-scripts 

# debian/rpm: dependency for sbl-doc
# set(CPACK_DEBIAN_DEVEL_PACKAGE_DEPENDS "libboost-dev, libcgal-dev, libgmp-dev, libmpfr-dev, libeigen3-dev, seqan-dev, librapidxml-dev, gromacs-dev, lp-solve, coinor-libipopt-dev, libflann-dev")
# set(CPACK_DEBIAN_DOC_PACKAGE_DEPENDS "sbl-devel") # the doc requires sbl-devel created by the 2 commands above
# set(CPACK_DEBIAN_APPS_PACKAGE_DEPENDS "sbl-devel")
# set(CPACK_DEBIAN_SCRIPTS_PACKAGE_DEPENDS "sbl-apps")

# todo: move into Info section above
set(CPACK_PACKAGE_GROUP "Development/Tools/Other")
set(CPACK_PACKAGE_CONTACT "sbl-contact@inria.fr")

# The native software paxr for archiving cannot handle long file names.
# We change it to gnutar but it is less portable
set(CPACK_DEBIAN_ARCHIVE_TYPE "gnutar")

#set(CPACK_GENERATOR "RPM" "DEB" "ZIP" "TGZ")
set(CPACK_GENERATOR "RPM")

set(CPACK_RPM_COMPONENT_INSTALL ON)

include(CPack) 

#i################################################################################
# Generation of applications
# Running 
#  cmake .. -DSBL_APPLICATIONS=XXX
# string XXX 
# Nb: ON adds all directories containing src/*cpp files  
#i################################################################################
if ( SBL_APPLICATIONS )
  if(SBL_APPLICATIONS STREQUAL "Core")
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

if ( SBL_TESTS ) 

  # list tests in Core
  file(GLOB TESTS_DIR "${CMAKE_CURRENT_SOURCE_DIR}/Core/*")
  #include CMakeLists.txt
  foreach(dir ${TESTS_DIR})
    file(GLOB REL_DIR RELATIVE "${dir}/tests" "${dir}/tests/*")
    if (EXISTS ${dir}/tests/${REL_DIR}/CMakeLists.txt) 
      add_subdirectory(${dir}/tests/${REL_DIR}) 
    endif()
  endforeach()

  include(CTest) 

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
    if(EXISTS ${dir}/examples/${REL_DIR}/CMakeLists.txt)
      add_subdirectory(${dir}/examples/${REL_DIR})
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
