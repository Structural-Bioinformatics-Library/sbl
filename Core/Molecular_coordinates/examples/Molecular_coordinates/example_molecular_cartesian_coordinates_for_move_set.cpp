#include <iostream>
#include <ESBTL/PDB.h>
#include <SBL/CSB/Particle_info_for_proteins.hpp>
#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
#include <SBL/IO/Molecular_covalent_structure_loader_from_PDB.hpp>
#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include <SBL/Models/Conformation_traits_vector.hpp>
#include <SBL/Models/Conformations_file_loader.hpp>


#include <SBL/CSB/Molecular_cartesian_coordinates_from_internal_for_move_set.hpp>
#include <SBL/CSB/Molecular_covalent_structure_with_ordering.hpp>

//Covalent Structure definition
typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>     																		Particle_traits;
typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits> 																		Particle_info;
typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info> 																		Covalent_structure;
typedef SBL::CSB::T_Molecular_covalent_structure_with_ordering<Covalent_structure> 														Covalent_structure_with_ordering;
typedef typename Covalent_structure::Particle_rep                                       												Particle_rep;
//Conformation definition
typedef SBL::Models::T_Conformation_traits<std::vector<double> >         																Conformation_traits;
typedef Conformation_traits::Conformation                      																			Conformation;
typedef SBL::Models::T_Conformations_file_loader<Conformation> 																			Conformations_loader;

//Covalent Structure definition
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure>                                           	Covalent_structure_builder;

//Loader
typedef SBL::IO::T_Molecular_covalent_structure_loader_from_PDB<Particle_traits, Covalent_structure, Covalent_structure_builder>        Covalent_structure_loader;
//Internal Coordinates
typedef SBL::CSB::T_Molecular_primitive_internal_coordinates<Conformation, Covalent_structure>                             				Internal_coordinates;
typedef SBL::CSB::T_Molecular_cartesian_coordinates_from_internal_for_move_set<Conformation, Covalent_structure,Covalent_structure_with_ordering>                  Cartesian_coordinates;
typedef SBL::CSB::T_Least_RMSD_cartesian<Conformation>         																			LRMSD;

int main(int argc, char *argv[])
{
  if(argc < 4)
    return -1;
  
  //Loads a PDB file.
  Conformations_loader conformation_loader;
  conformation_loader.add_input_pdb_file_name(argv[1]);
  //bug: loader with pdb file directly
  conformation_loader.set_loaded_hydrogen(true);
  conformation_loader.load(true, std::cout);
  
  Conformation C = conformation_loader.get_geometric_model_ensemble(0)[0];
  
  //Loads a covalent structure from the same PDB file.
  Covalent_structure_loader structure_loader;
  structure_loader.set_occupancy_factor(atoi(argv[3]));
  structure_loader.add_input_file_name(argv[2]);
  structure_loader.load(false, std::cout);
  Covalent_structure S = structure_loader.get_covalent_structure(0);
  //Creation of the rigid Body
  std::vector<Particle_rep> particles(S.particles_begin(), S.particles_end());
  std::vector<Particle_rep> rigidbody(4);
  Internal_coordinates ic;
  std::vector<std::vector<Particle_rep>> rigidbodies(1);
  //Internal coordinates: Bond map computation
    std::map<Covalent_structure::Bond_rep, double> bond_distances;
  for(Covalent_structure::Bonds_iterator it = S.bonds_begin(); it != S.bonds_end(); it++)
	{
    bond_distances[S.get_cannonized_rep(*it)] = ic.get_distance(C, S, S.get_particles(*it).first, S.get_particles(*it).second);
	}
  //Internal coordinates: Bond angle map computation
  std::map<Covalent_structure::Bond_angle_rep, double> bond_angles;
  for(Covalent_structure::Bond_angles_iterator it = S.bond_angles_begin(); it != S.bond_angles_end(); it++)
    {
      bond_angles[S.get_cannonized_rep(*it)] = ic.get_bond_angle(C, S, S.get_cannonized_rep(*it));
    }
  //Internal coordinates: Torsion angle map computation
  std::map<Covalent_structure::Torsion_angle_rep, double> dihedral_angles;
  for(Covalent_structure::Dihedral_angles_iterator it = S.dihedral_angles_begin(); it != S.dihedral_angles_end(); it++)
    {
    dihedral_angles[S.get_cannonized_rep(*it)] = ic.get_torsion_angle(C, S, S.get_cannonized_rep(*it));
    }
  Covalent_structure::Torsion_angle_rep Initial_points=dihedral_angles.begin()->first;
  Covalent_structure_with_ordering::Context ABC(3);
  Particle_rep a = S.get_particle_rep(Initial_points,0);
  Particle_rep b = S.get_particle_rep(Initial_points,1);
  Particle_rep c = S.get_particle_rep(Initial_points,2);
  Particle_rep D = S.get_particle_rep(Initial_points,3);
  ABC[0]=a;ABC[1]=b;ABC[2]=c;
  Covalent_structure_with_ordering  Swo;
  rigidbody[0]=a;rigidbody[1]=b;rigidbody[2]=c;rigidbody[3]=D;
  rigidbodies[0]=rigidbody;
  Swo(S,rigidbodies);
  Cartesian_coordinates cc;
  Conformation C2= cc(S, bond_distances, bond_angles, dihedral_angles,C,Swo);
  std::cout << "lRMSD computed coordinates vs original ones using valid rigid body: " << LRMSD()(C, C2) << std::endl;
  Swo(S,ABC,D);//without rigid body starting point and context have to be given
  Conformation C3= cc(S, bond_distances, bond_angles, dihedral_angles,Swo);
  std::cout << "lRMSD computed coordinates vs original ones without rigid body: " << LRMSD()(C, C3) << std::endl;
  rigidbodies[0].push_back(particles[particles.size()-1]);
  Swo(S,rigidbodies);
  Conformation C4= cc(S, bond_distances, bond_angles, dihedral_angles,C,Swo);
  std::cout << "lRMSD computed coordinates vs original ones with all atoms in rigid body: " << LRMSD()(C, C4) << std::endl;
  rigidbody.resize(1);
  rigidbody[0]=D;
  rigidbodies[0]=rigidbody;
  Swo(S,rigidbodies);
  Conformation C5= cc(S, bond_distances, bond_angles, dihedral_angles,C,Swo);
  std::cout << "lRMSD computed coordinates vs original ones with invalid rigid body of size one: " << LRMSD()(C, C5) << std::endl;
  return 0;
}
