# T_Molecular_covalent_structure

* (GC?; moved to MCS) added a <int, Particle_rep> map attribute atomSerialNumber_to_particleRep and a corresponding get_atom_serial_number_particle to be able to locate a corresponding covalent structure node from a Molecular_system::Atom. The other way around was already possible as each covalent structure node is shipped with a pointer to a Molecular_system::Atom. get_sub_structure() is also modified to construct the atomSerialNumber_to_particleRep map of the substructure's particle rep to the molecular system.

# T_Molecular_covalent_structure_loader
* (??) make_covalent_structure_conformation_mapping() now adds entries to atomSerialNumber_to_particleRep for each
atom in the molecular system


# Overview of low level operations: node creation and coordinate mapping
# i ##############################################################################


# Todo - Notes
# i ##############################################################################

## fc

* check whether we should also have Particle_info_for_nucleic_acids.
a priori, nope, since the four-tuple of info is the same. a renaming should suffice.

