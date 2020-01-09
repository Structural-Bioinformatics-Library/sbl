#include <iostream>
#include <../../../Third_party_libraries/ESBTL/ESBTL-1.0-beta01/include/ESBTL/PDB.h>
#include <SBL/CSB/Particle_info_for_proteins.hpp>
#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
#include <SBL/IO/Molecular_covalent_structure_loader_from_PDB.hpp>
#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
#include <SBL/CSB/Molecular_cartesian_coordinates.hpp>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include <SBL/Models/Conformation_traits_vector.hpp>
#include <SBL/Models/Conformations_file_loader.hpp>

//Covalent Structure definition
typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>     Particle_traits;
typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits> Particle_info;
typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info> Covalent_structure;
typedef typename Covalent_structure::Particle_rep                                                    Particle_rep;
//Conformation definition
typedef SBL::Models::T_Conformation_traits<std::vector<double> >         Conformation_traits;
typedef Conformation_traits::Conformation                      Conformation;
typedef SBL::Models::T_Conformations_file_loader<Conformation> Conformations_loader;

//Covalent Structure definition
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins
<Covalent_structure>                                           Covalent_structure_builder;
//Loader
typedef SBL::IO::T_Molecular_covalent_structure_loader_from_PDB<Particle_traits, Covalent_structure, Covalent_structure_builder>               Covalent_structure_loader;
//Internal Coordinates
typedef SBL::CSB::T_Molecular_primitive_internal_coordinates
<Conformation, Covalent_structure>                             Internal_coordinates;
typedef SBL::CSB::T_Molecular_cartesian_coordinates
<Conformation, Covalent_structure>                             Cartesian_coordinates;

typedef SBL::CSB::T_Least_RMSD_cartesian<Conformation>         LRMSD;

int main(int argc, char *argv[])
{
  if(argc < 3)
    return -1;
  
  //Loads a PDB file.
  Conformations_loader conformation_loader;
  conformation_loader.add_input_pdb_file_name(argv[1]);
  //bug: loader with pdb file directly
  conformation_loader.set_loaded_hydrogen(true);
  conformation_loader.load(true, std::cout);
  Conformation C = conformation_loader.get_geometric_model_ensemble(0)[0];
  conformation_loader.set_model_number(4);
  std::cout << conformation_loader.get_number_of_models() << std::endl;
  //Loads a covalent structure from the same PDB file.
  Covalent_structure_loader structure_loader;
  structure_loader.set_occupancy_factor(atoi(argv[2]));
  structure_loader.add_input_file_name(argv[1]);
  structure_loader.load(true, std::cout);
  Covalent_structure S = structure_loader.get_covalent_structure(0);
  std::ofstream out("struct.dot");
  S.print(out);
  out.close();
  Internal_coordinates ic;
  //Iterate over bonds, bond angles and dihedral angles
  
  std::map<Covalent_structure::Bond_rep, double> bond_distances;
  for(Covalent_structure::Bonds_iterator it = S.bonds_begin(); it != S.bonds_end(); it++)
    bond_distances[S.get_cannonized_rep(*it)] = ic.get_distance(C, S, S.get_particles(*it).first, S.get_particles(*it).second);
  std::map<Covalent_structure::Bond_angle_rep, double> bond_angles;
  for(Covalent_structure::Bond_angles_iterator it = S.bond_angles_begin(); it != S.bond_angles_end(); it++)
    {
      bond_angles[S.get_cannonized_rep(*it)] = ic.get_bond_angle(C, S, S.get_cannonized_rep(*it));
    }
  std::map<Covalent_structure::Torsion_angle_rep, double> dihedral_angles;
  for(Covalent_structure::Dihedral_angles_iterator it = S.dihedral_angles_begin(); it != S.dihedral_angles_end(); it++)
    {
    dihedral_angles[S.get_cannonized_rep(*it)] = ic.get_torsion_angle(C, S, S.get_cannonized_rep(*it));
    }
  //compare cartesian coorinates coputed with original ones using lRMSD
  Cartesian_coordinates cc;
  Conformation Cp = cc(S, bond_distances, bond_angles, dihedral_angles);
  Cp = cc(S, bond_distances, bond_angles, dihedral_angles);
  std::cout << "lRMSD  computed coordinates vs original ones: " << LRMSD()(C, Cp) << std::endl;
  return 0;
}
