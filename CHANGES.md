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
