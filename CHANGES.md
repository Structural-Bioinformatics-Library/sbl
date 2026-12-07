# 2.1.0
- Add UCSF ChimeraX plugin support across AutoCLIP (`--format chimerax`), `Molecular_viewers` (including the safe-Tcl `vmd_to_chimerax` converter mirroring VMD scenes as ChimeraX models), `sbl-chimerax-plugin-install.py`, `sbl-install-plugins --chimerax`, CMake installation, background execution with cancel, QtPdf PDF-output fallback when PyMuPDF is absent, and shipped `chimerax.tar.gz` bundles for the 8 molecular-viewer applications
- Harden and modernize AutoCLIP-generated plugins: execute CLI and post-analysis commands as argument vectors (`shell=False`), sanitize uploaded filenames in per-session temporary directories with safer output-directory checks and session cleanup, pin NGL Viewer to `2.5.0` alongside Three.js `0.161.0`, ship `requirements.txt` with every generated project, and run PyMOL analyses in the background
- Improve AutoCLIP CLI introspection, widgets, and UX: inspect Python CLIs directly via their `argparse` parser, preserve single-dash multi-character flags and colon-separated help (e.g., LAMMPS/MSMS) with safer help-default prefilling, add `Combobox` (`isChoice:`) and `Spinbox` (`isSpin:`) entry types, add `--spec`, `--no-env-capture`, and `--feedback-url` flags (embedding footer feedback links in all generated plugin GUIs and the web launcher dashboard), support picking open viewer models and resolving/fetching typed structure IDs on desktop hosts (hiding fetched structures at Run), and normalize VMD molecule paths
- Add the `pixi run test-autoclip` pytest suite with unit, regression, security, and smoke tests covering all 33 generated plugins (plus end-to-end tests against real SBL binaries for six applications)
- Add new Core packages `Secondary_structure_identification` (vendored header-only DSSP 4.5.5 engine and `sbl-sse-dssp`), `Dimensionality_reduction` (classical/landmark MDS), `Fixed_radius_near_neighbors`, and `Biomolecular_complex` (replacing `Biomolecule_representation`), and sync restored packages from `exp/NS`
- Extend `Conformational_ensemble_analysis` with `sbl-conf-ensemble-kmeanspp.exe` (K-means++ seeding-based clustering and MDS embedding with Jupyter demo)
- Improve `Alphafold_analysis` (ABSTRAQT parallelization and bug fixes; quieter batch mode skipping empty files), `Structural_motifs` (ChimeraX alignment scripts and engine lifetime fixes), `Tripeptide_loop_closure` (refine irrational polynomial roots to working `Gmpfr` precision), `PDB_utilities` (fix off-by-one index in `sbl-pdb-align`), `Cluster_spherical` (fix R^2 formula for COM outliers), and `Linear_polymer_representation` (Spectraldom fix)
- Modernize CMake, build, and Pixi packaging: select C++20 (with C++17 fallback), support Eigen 3.4+ / Eigen 5, assume CGAL >= 5.0, standardize package `CMakeLists.txt` files (`sbl-check-cmakelists.py`), silence SeqAn, CGAL CMP0167, Boost, and Pixi manifest warnings, drop obsolete `UseSBLWith*.cmake`, pin macOS package builds to clang 19 with `macos = "14.0"` for prebuilt PyQt6 wheels (`requires-pixi >= 0.71.3`), pin GROMACS per platform, have `pixi run install` reconfigure existing build directories first, and install only git-tracked demo files
- Update documentation, CI, and licensing: refresh AutoCLIP user manual (updated figures, logo, geometry/toy examples, and ChimeraX docs), fix Doxygen 1.18 crash and duplicate-label warnings, decouple online doc publishing in `.gitlab-ci.yml`, and update `LICENSE.txt` (copyright years 2008–2026)

# 2.0.6
- Rename the cross-platform plugin-generation application to AutoCLIP, including its package paths, documentation, and `sbl-autoclip.py` command

# 2.0.5
- Fix MISA output filenames so empty prefixes do not produce stray separators, while preserving compatibility with older generated GUIs that pass `""` as the empty prefix
- Extend the direct and unified molecular-system loaders with selectable mmCIF author or label chain IDs, correct per-file chain selection and invalid-file result mapping, and keep disulfide bonds consistent with chain filters
- Improve generated plugins by making `--post-script` optional, supporting generic file uploads in web templates, assigning correct labels to Panel file inputs, using generated window titles for PyMOL menu entries, avoiding VMD connections when no visualization files are produced, and generating fixed-width unique IDs
- Add a self-contained plugin-generation toy example to the SBL plugin guide

# 2.0.4
- Improve MISA robustness with mmCIF input support alongside PDB, DSSP v4 parsing with fallback for older DSSP releases, preserved residue insertion codes, PDB resolution fallback, restored BSA/Delta ASA coloring, and safer handling of empty ranges and output directories
- Keep water loading enabled by default with a new `--no-water` opt-out, and make no B-factor normalization the default
- Improve MISA and InterVor execution by selecting the correct interface XML for each structure and chain pair, invoking InterVor once per bound complex with both PyMOL and VMD output, running InterVor and VORLUME concurrently, fixing relative `--odir` paths, and fixing VMD mediator-water selections for blank-chain PDB records
- Improve MISA visualization and comparison tools with underlined interface residues, cleaner raw-data output, optional `--xrange` plot compaction, the new `sbl-misa-generator.py`, and PyMOL/VMD pairwise residue selections
- Add sequence-based residue reindexing and sequence-guided structure-alignment scripts for PDB/mmCIF structures
- Extend PDB utilities with per-entry chain selection for fetch and parse workflows, mmCIF author-chain control, selected-chain rendering, multiple residue ranges, and structure-resolution reporting and filtering
- Extend AlphaFold analysis with optional AIUPred disorder analysis, configurable p-value and minimum connected-component thresholds, and corresponding VMD, PyMOL, and Web plugin controls
- Update the ABSTRAQT local-structure scoring and training implementation and its model parameters
- Improve generated plugins with detachable PDF viewers, correct handling of `--prefix-dir` as a relative prefix, and consistent execution relative to the selected input structure
- Add the `sbl-seeding-euclidian` command-line application and update seed-selection and reselection implementations to report cluster labels and seeding costs
- Fix molecular-interface construction by canonicalizing three-element Delaunay triangle keys, and remove duplicate chi-iterator declarations that caused compiler warnings

# 2.0.3
- Web plugins launcher (local mode): add token-based authentication to prevent unauthorized access on shared machines
- Web plugins launcher (local mode): switch plugin ports from fixed pool (9100–9199) to OS-assigned ephemeral ports to eliminate multi-user port conflicts
- Add Bokeh auth module (panel_auth.py) for token validation on Panel plugin servers
- Update the AutoCLIP user manual and SBL installation guide with security and multi-user documentation
- Fix two-plugin routing conflict in remote (Nginx) mode
- Fix Doxygen documentation CSS styling issue

# 2.0.2
- Web plugins launcher: add local and remote operating modes
- NGL/Three.js viewer: switch from a dedicated server process to static file serving (Nginx alias in remote mode, FastAPI StaticFiles mount in local mode)
- Add production deployment files for sbl.inria.fr/plugins
- Add file-locked port registry (ports 9100–9199) with stale-process reaping for robust concurrent session management
- Update the AutoCLIP user manual with detailed deployment stack documentation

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
- Introduce the AutoCLIP application to generate cross-platform GUI bundles (VMD, PyMOL, Web) from a single specification. Newly generated plugins include:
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
