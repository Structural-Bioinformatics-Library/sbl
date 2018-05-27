#include <iostream>

#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
#include <SBL/CSB/Particle_info_for_proteins.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
#include <SBL/IO/Molecular_covalent_structure_loader_from_PDB.hpp>
#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>

#include <SBL/Models/Conformation_traits_vector.hpp>
#include <SBL/Models/Conformations_file_loader.hpp>

//Conformation definition
typedef SBL::Models::T_Conformation_traits<std::vector<double> >         Conformation_traits;
typedef Conformation_traits::Conformation                      Conformation;
typedef SBL::Models::T_Conformations_file_loader<Conformation> Conformations_loader;

//Covalent Structure definition
typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>     Particle_traits;
typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits> Particle_info;
typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info> Covalent_structure;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins
<Covalent_structure>                                           Covalent_structure_builder;
typedef SBL::IO::T_Molecular_covalent_structure_loader_from_PDB
<Particle_traits, Covalent_structure, Covalent_structure_builder> Covalent_structure_loader;

//Internal Coordinates
typedef SBL::CSB::T_Molecular_primitive_internal_coordinates
<Conformation, Covalent_structure>                             Internal_coordinates;

int main(int argc, char *argv[])
{
  if(argc < 3)
    return -1;
  
  //Loads a PDB file.
  Conformations_loader conformation_loader;
  conformation_loader.add_input_pdb_file_name(argv[1]);
  conformation_loader.set_loaded_hydrogen(true);
  conformation_loader.load(true, std::cout);
  
  Conformation C = conformation_loader.get_geometric_model_ensemble(0)[0];
  
  //Loads a covalent structure from the same PDB file.
  Covalent_structure_loader structure_loader;
  structure_loader.add_input_file_name(argv[2]);
  structure_loader.load(true, std::cout);

  Covalent_structure S = structure_loader.get_covalent_structure(0);

  Internal_coordinates ic;
  //Iterate over bonds, bond angles and dihedral angles
  std::vector<double> bond_distances;
  ic.get_bond_distances(C, S, std::back_inserter(bond_distances));
  std::vector<double> bond_angles;
  ic.get_bond_angles(C, S, std::back_inserter(bond_angles));
  std::vector<double> dihedral_angles;
  ic.get_dihedral_angles(C, S, std::back_inserter(dihedral_angles));

  std::cout << "bond distances : " << bond_distances.size() << std::endl;
  std::cout << "bond angles : " << bond_angles.size() << std::endl;
  std::cout << "dihedral angles : " << dihedral_angles.size() << std::endl;

  return 0;
}
