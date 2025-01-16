 
# Molecular_covalent_structure_instantiations.hpp
 
we instantiate in // the four main types of atoms Atom_with_flat_info_traits T_Atom_with_flat_info_and_annotations_traits T_Atom_with_hierarchical_info_traits T_Atom_with_hierarchical_info_and_annotations_traits
with 2 options for the geometric representation.

we define accordingly 8 covalent structures: MCS_FIT;  MCS_FIAT; MCS_HIT;  MCS_HIAT; MCS_FIT_EPIC; MCS_FIAT_EPIC; MCS_HIT_EPIC; MCS_HIAT_EPIC;
 
these yield 8 MCS builders for proteins and 8 for nucleic acids, whence 8 also for biomolecules

finally, this yields 4 loaders for biomolecules
 
# Protein_representation_instantiations.hpp

The Protein_representation is parameterized by the PCRep, which itselfs depends on the Atom type, the covalent structure, and the conformation
The Protein_representation_loader depends on the Protein_rep and on the loader (which knows the builders)

We therefore obtain 
 Protein_representation_FIT;   Protein_loader_FIT;
  Protein_representation_FIAT;  Protein_loader_FIAT; 
  Protein_representation_HIT;  Protein_loader_HIT; 
  Protein_representation_HIAT; Protein_loader_HIAT;
  
  bravo !

# Applications working on proteins choose their representations !!!
