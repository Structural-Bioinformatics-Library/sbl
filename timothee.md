
# doc files being updated:

* doc/SBL/sbl-terminology.dox
* Models/MolecularGeometryLoader/doc/SBL/MolecularGeometryLoader/UserManual.dox
* Core/Molecular_covalent_structure/doc/SBL/Molecular_covalent_structure/UserManual.dox
* Core/Protein_representation/doc/SBL/Protein_representation/UserManual.dox

# Files and classes whose user need a revamp
	
File: Core/Molecular_covalent_structure/include/SBL/IO/Atomic_filters_and_flags_for_loaders.hpp
class Atomic_filters_and_flags_for_loaders



File: Core/Molecular_covalent_structure/include/SBL/IO/Molecular_covalent_structure_loader_from_PDB.hpp
Class: T_Molecular_covalent_structure_loader_from_PDB
	* mention Base_for_molecular_conformation_and_topology_loaders
	


File: Core/Protein_representation/include/SBL/IO/Protein_representation_loader.hpp 
Class: T_Protein_representation_loader;
	* inherits T_Molecular_covalent_structure_loader_from_PDB
	
	
Core/Molecular_covalent_structure/include/SBL/IO/Molecular_covalent_structure_loader_from_MOL.hpp
	* ???
	
	
# todo

* check examples and executables : update templates in Covalent_structure_from_PDB
T_Molecular_covalent_structure_loader_from_PDB

dulfer-fcazals> clear ; ack T_Molecular_covalent_structure_loader_from_PDB --type=hpp | ack typedef
