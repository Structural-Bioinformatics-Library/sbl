# 2.0.2
- Web plugins launcher: add local and remote operating modes
  - Local mode runs on port 8700 for single-user desktop use (no Nginx required)
  - Remote mode runs on port 9000 behind Nginx with TLS, systemd service management, and dynamic routing via an auto-generated Nginx map
- NGL/Three.js viewer: switch from a dedicated server process to static file serving (Nginx alias in remote mode, FastAPI StaticFiles mount in local mode)
- Add production deployment files for sbl.inria.fr/plugins
  - Nginx reverse-proxy configuration with WebSocket support for Panel/Bokeh
  - systemd service unit for the web plugins launcher
  - Server install script (`sbl-install-server.sh`) automating runtime directories, sudoers rules, Nginx setup, and service activation
- Add file-locked port registry (ports 9100–9199) with stale-process reaping for robust concurrent session management
- Update Plugin_manager user manual with detailed deployment stack documentation

# 2.0.1
- Improve stability of web plugins in multi-user and multi-session scenarios by fixing related issues

# 2.0.0-beta.4
- Rename plugins
- Fix the clean up issue of the pdb files when closing the VMD plugin GUI window
- Integrate pymol plugins into menu entry
- Change PDB loader to ESBTL
- Fix the support for CIF result view in plugins

# 2.0.0-beta.3
- Split Anaconda deployment into `sbl` and `sbl-doc` packages
  - `sbl` includes compiled executables and scripts, Python modeuls, plugins for VMD, PyMOL, and web servers, and header/CMake files for developers.
  - `sbl-doc` includes documentation sources, figures, examples, and demos only.
- Fix an issue where TLC plugin solution structures did not refresh correctly between runs
- Fix an issue where update entries were incorrectly parsed as main executable inputs
- Adjust the input entry order in the Kpax plugin so that each PDB entry is immediately followed by its corresponding chain
- Add support in `selected_flags.txt` for specifying info messages, default values, and entry types for each flag
- Fix port conflicts when running multiple Panel-based web apps concurrently (Note: if two Panel apps starts at the same path, they still share the same visualization files for the viewer)

# 2.0.0-beta.2
- Safer handling of plugin output directories
  - `$HOME` and the filesystem root can no longer be used as plugin output directories.
  - If the chosen output directory already exists, it is automatically backed up to a versioned folder named `<name>_v<num>`.
  
# 2.0.0-beta.1
- Introduce the Plugin Manager application to generate cross-platform GUI bundles (VMD, PyMOL, Web) from a single specification. Newly generated plugins include:
  - Applications/Space_filling_model_surface_volume/plugins
  - Applications/Space_filling_model_interface/plugins
  - Applications/Space_filling_model_interface_finder/plugins
  - Applications/Kpax/plugins
  - Applications/Spectral_domain_explorer/plugins
  - Applications/Multiple_interface_string_alignment/plugins
  - Applications/PDB_utilities/plugins
  - Core/Tripeptide_loop_closure/plugins
  - Core/Alpha_complex_of_molecular_model/plugins (Web only)
- Adopt a pixi-based build and packaging workflow for all supported platforms.
- Dependency updates:
  - Require libcifpp 9.0.* to build and run.
  - Ship seqan 1.4.2 inside Third_party_libraries.

# 1.7.1
 - Reanmes Spectrus application to Spectral_domain_explorer
 
# 1.7.0
 - Adds Spectrus application and associated notebook
 - Fix Conformational ensemble analysis python script
 - Fix some documentation (references)
 - Fix usage of paths listed in a file to read several pdb files at once
 
# 1.6.2
- Fixes to demos hosted on sbl.inria.fr.
- Use default objects (SBL::IO::Default_*) *where possible.
- Removes default template argument in Molecular_covalent_structure_builder.
- Fix a bug related to taking a pointer as reference.
- Use float to retrieve coordinates in MCS loader.
- Use "mon_id" instead of "pdb_mon_id" to retrieve residue name from pdb / mmcif files.
- Updates conda packaging to ensure working linux package.

# 1.6.1
- Renames hetatms setters to hetatoms. #68.
- Fix water / hetatms molecules loading. #65.
- Fix SFMI pymol plugin when water molecules are absent.
- Fix alt_id. #66.
- Fix MISA pymol plugin on arm-64, dssp executable is mkdssp. #64.
- Renames loader files from .h to .hpp

# 1.6.0
- libcifpp is used as dependency to read mmCIF and PDB files

- Major changes to:
  - Molecular_system_loader
  - Molecular_covalent_structure_loader
  - Molecular_conformation_loader
  - Protein_representation_loader
  - ESBTL is removed, some concepts such as the Molecular system and its internal composing objects are part of a new Molecular_system package


# 1.5.2
- minor changes in c++ implementations (adapt to boost version, fix return statement, change triangle colors in voronoi output)
- first release of the Panel demos and associated base code

# 1.5.1
