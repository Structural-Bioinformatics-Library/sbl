#include <iostream>
#include <sstream>
#include <iterator>
#include <algorithm>

//! [includes]
#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
#include <SBL/CSB/Particle_info_for_proteins.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
#include <SBL/IO/Protein_representation_loader.hpp>
#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
#include <SBL/CSB/Polypeptide_chain_with_mutable_internal_coordinates.hpp>
#include <SBL/CSB/Protein_representation.hpp>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include <iostream>
#include <fstream>
#include <string>
//! [includes]

//! [typedefs]
typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>                               Particle_traits;
typedef typename Particle_traits::Molecular_system                                        Molecular_system;
typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>                           Particle_info;
typedef SBL::CSB::T_Particle_info_traits<Particle_info>                                   Particle_info_traits;

typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                           Covalent_structure;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure> Covalent_structure_builder;

typedef std::vector<double>                                                               Conformation;

typedef SBL::CSB::T_Molecular_primitive_internal_coordinates
<Conformation, Covalent_structure>                                                        Internal_coordinates;
typedef SBL::CSB::T_Least_RMSD_cartesian<Conformation>                                    LRMSD;

typedef SBL::CSB::T_Polypeptide_chain_with_mutable_internal_coordinates<Particle_traits, Covalent_structure, Conformation>   Polypeptide_chain_representation;

typedef SBL::CSB::T_Protein_representation<Polypeptide_chain_representation> Protein_representation;

typedef SBL::IO::T_Protein_representation_loader
<Protein_representation, Covalent_structure_builder>           Protein_representation_loader;
//! [typedefs]

int main(int argc, char *argv[])
{
  if(argc < 3)
    return -1;
  
  //Loads the covalent structure and the conformation from a PDB file.
  Protein_representation_loader loader;
  loader.add_input_pdb_file(argv[1]);
  loader.set_allow_incomplete_chains(true);
  loader.set_occupancy_factor(3);
  //loader.set_loaded_chains("C"); 
  bool b = loader.load(true, std::cout);
  if(!b)
    return -1;
  Protein_representation& prot = loader.get_protein(0);
  
  for(Protein_representation::Polypeptide_chains_iterator it = prot.chains_begin(); it != prot.chains_end(); it++)
    {
      Polypeptide_chain_representation& P = it->second;

      //Get the original conformation
      Conformation C1 = P.get_conformation();
/*
      //Get the third residue and add it as a rigid body :
      {
	Polypeptide_chain_representation::Residues_const_iterator it = P.residues_begin();
	std::advance(it, 2);
	P.add_rigid_body((*it).residue_sequence_number());
      }
*/
      P.get_rigid_specification(argv[2]);
      // //! [rigidify-ss]
      // //Rigidy all the secondary structure elements
      // {
      // 	P.rigidify_secondary_structures();
      // }
      // //! [rigidify-ss]
      
      //Move the first bond , first bond angle and first dihedral angle
      /*
      {
	Polypeptide_chain_representation::Bond_iterator it = P.bonds_begin();
	P.set_bond_length(*it, (*it).get_bond_length() + 0.1);
      }
      {
	Polypeptide_chain_representation::Bond_angle_iterator it = P.bond_angles_begin();
	P.set_valence_angle(*it, (*it).get_valence_angle() + 0.1);
      }
      {
	Polypeptide_chain_representation::Dihedral_angle_iterator it = P.dihedral_angles_begin();
	P.set_dihedral_angle(*it, (*it).get_dihedral_angle() + 0.1);
      }
      */
      //Recompute the conformation and get it:
      P.recompute_conformation();
      Conformation C2 = P.get_conformation();

      //Compare conformations :
      std::cout << LRMSD()(C1, C2) << std::endl;
    }
  return 0;

}
