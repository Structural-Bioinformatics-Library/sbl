# Todo

* in specialized builders: make_backbone() -> make_backbone_unit() 
eg for proteins, we only make N-CA-C
* in the doc: add picture send to charles ie specialized-builders.jpg


# Overview of low level operations: node creation and coordinate mapping
# i ##############################################################################

The class T_Molecular_covalent_structure_loader is the orchestra conductor.

* to get into the mood, inspect:
T_Molecular_covalent_structure_loader<Molecular_covalent_structure_builder_>::
    load_molecular_covalent_structures(void) {

main step 1. creation of the covalent structure
	 Molecular_covalent_structure_builder mcs_builder(Self::m_coarse_level, Self::m_allow_incomplete_chains);
	
main step 2. setting of coordinates
  int index = Self::make_covalent_structure_conformation_mapping(model, mcs);
this function iterates on all atoms, and for each: grabs the corresponding
graph node using Particle_info, and if found, sets the coordinates
	
## main step 1: covalent graph creation
the  cov_struct builder add particles via 
 return S.add_particle(this->m_info_builder(S, chain_name, res_id, ins_code, residue_name, atom_name, ter));

* the add_particle comes from T_Molecular_covalent_structure<ParticleInfo>::add_particle(const Particle_info& info), which does 2 critical things:
1. creation of a new graph node and setting of its attributes (Particle_info& info)
2. creation of an entry <particle_info, Particle_rep> in the map m_particleInfo_to_particleRep
NB: this is critical since when setting coordinates with the function 
include/SBL/IO/Molecular_covalent_structure_loader.hpp
	make_covalent_structure_conformation_mapping(model, mcs);

## main step 2: setting of coordinates 
the critical function is 
   std::pair<bool, typename Molecular_covalent_structure::Particle_rep> p =  Self::m_info_finder(mcs, s1, s2, s3, s4);

since it returns the graph node to which the coords will be associated. this graph node
must have been set by main step 1.


# Main classes
# i ##############################################################################

## SBL/IO/Molecular_covalent_structure_loader.hpp

the main class, which creates the covalent structures, and associates coordinates.

## SBL/CSB/Molecular_covalent_structure_builder_generic.hpp :

T_Molecular_covalent_structure_builder_genericMolecular_covalent_structure_, SpecializedCSBuilder> : 
a generic addition of nodes / edges to a covalent structure assuming
a polymer of units also called residues.

The  SpecializedCSBuilder must provide 3 operations: 
make_first_residue(), make_residue(), make_last_residue().

In doing so, nodes and edges are added to a covalent structure passed as argument.


##  SBL/CSB/Molecular_covalent_structure_builder_proteins.hpp : 

the class T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure_> implements
make_first_residue(), make_residue(), make_last_residue() to build a polymer of amino acids.


##  SBL/CSB/Molecular_covalent_structure_builder_nucleic_acids.hpp : 

the class T_Molecular_covalent_structure_builder_for_nucleic_acids<Molecular_covalent_structure_> implements
make_first_residue(), make_residue(), make_last_residue() to build a polymer of bases.


##  SBL/CSB/Molecular_covalent_structure_builder_biomolecules.hpp

the class  T_Molecular_covalent_structure_builder_for_biomolecules<CovStructBuilderForProteins,CovStructBuilderForNucleicAcids> is parameterized by two specialized builders for proteins and nucleic acids respectively.

It contains two data members corresponding to these builders.

It main operator 
    operator()(const std::map<std::string, std::vector<Residue_info>>& chain_residue_info, Molecular_covalent_structure& S)
	
processes a map, whose (key,value) pairs give access to a vector of
residues for each chain.  Upon processing a vector, the length of the
name of the first residue is inspected, and used to decide which
specialized builder must be called.

In practice, this class is instantiated with the two specialized
builders, which are themselves instantiated with the same covalent
structure:

  typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_biomolecules<Cov_struct_builder_proteins, Cov_struct_builder_nucleic_acids> Default_molecular_covalent_structure_builder;

This design makes it possible to create a graph containing different
connected components for proteins and nucleic acids.  It is also
possible to edit this graph and create a covalent bond between both,
if such a bond exists.

NB: Default_molecular_covalent_structure_builder is the builder to use in practice.

## Notes
* Molecular_covalent_structure_builder_for_proteins has been replaced by the 4 previous files


# Todo - Notes
# i ##############################################################################

## fc

* check whether we should also have Particle_info_for_nucleic_acids.
a priori, nope, since the four-tuple of info is the same. a renaming should suffice.

## Charles

* spot the comments
  // xfc2chr a toi de jouer
