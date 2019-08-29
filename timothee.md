
# Files and classes whose user need a revamp
	
File: Core/Molecular_covalent_structure/include/SBL/IO/Base_for_molecular_conformation_and_topology_loaders.hpp 
class Base_loader_for_conformation_and_topology


File: Core/Molecular_covalent_structure/include/SBL/IO/Molecular_covalent_structure_loader_from_PDB.hpp
Class: T_Molecular_covalent_structure_loader_from_PDB
	* mention Base_for_molecular_conformation_and_topology_loaders
	

File: Models/MolecularGeometryLoader/include/SBL/Models/Conformations_file_loader.hpp
Class: T_Conformations_file_loader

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
