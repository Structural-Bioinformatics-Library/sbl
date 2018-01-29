#include <iostream>
#include <sstream>
#include <iterator>
#include <algorithm>

//! [includes]
#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
#include <SBL/Models/PDB_file_loader.hpp>
#include <SBL/CSB/Particle_info_for_proteins.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
#include <SBL/IO/Protein_representation_loader.hpp>
#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
#include <SBL/CSB/Polypeptide_chain_representation.hpp>
//! [includes]

//! [typedefs]
typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>                               Particle_traits;
typedef typename Particle_traits::Molecular_system                                        Molecular_system;
typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>                           Particle_info;
typedef SBL::CSB::T_Particle_info_traits<Particle_info>                                   Particle_info_traits;

typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>                 File_loader;

typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                           Covalent_structure;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure> Covalent_structure_builder;

typedef std::vector<double>                                                               Conformation;

typedef SBL::CSB::T_Molecular_primitive_internal_coordinates
<Conformation, Covalent_structure>                                                        Internal_coordinates;

typedef SBL::IO::T_Protein_representation_loader
<Particle_traits, Covalent_structure, Covalent_structure_builder, Conformation>           Protein_representation_loader;

typedef SBL::CSB::T_Polypeptide_chain_representation <Particle_traits, Covalent_structure, Conformation>   Polypeptide_chain_representation;
//! [typedefs]

int main(int argc, char *argv[])
{
  if(argc < 2)
    return -1;
  
  //! [loading]   
  //Loads the covalent structure and the conformation from a PDB file.
  File_loader pdb_loader;
  Protein_representation_loader loader;
  loader.add_input_pdb_file(argv[1]);
  pdb_loader.add_input_file_name(argv[1]);
  bool b = loader.load(true, std::cout);
  if(!b)
    return -1;
  b = pdb_loader.load(true, std::cout);
  if(!b)
    return -1;
  const Covalent_structure& S = loader.get_covalent_structure(0);
  const Conformation& C = loader.get_conformations_ensemble(0)[0];
  const typename Molecular_system::Model& M = pdb_loader.get_geometric_model(0);
  Polypeptide_chain_representation P(M, S, C);
  //! [loading]

  //! [count-elements]
  //Count the number of elements of each type :
 
  std::cout << std::endl << "Number of elements of each type : " << std::endl;
  std::map<std::string, std::size_t> elements;
  for(Polypeptide_chain_representation::Atoms_iterator it = P.atoms_begin(); it != P.atoms_end(); it++)
    {
      std::string element = (*it).element();
      std::map<std::string, std::size_t>::iterator find = elements.find(element);
      if(find == elements.end())
        find = elements.insert(std::make_pair(element, 0)).first;
      find->second++;	
    }
  for(std::map<std::string, std::size_t>::const_iterator it = elements.begin(); it != elements.end(); it++)
    std::cout << it->first << " : " << it->second << std::endl;

  //! [count-elements]

  //! [temp-factor]
  //Compute min / max / average of temperature factors :
  double min_B = 0, max_B = 0, ave_B = 0;
  for(Polypeptide_chain_representation::Atoms_iterator it = P.atoms_begin(); it != P.atoms_end(); it++)
    {
      double B = (*it).temperature_factor();
      if(it == P.atoms_begin())
        {min_B = B;max_B = B;}
      else
        {
          if(max_B < B)max_B = B;
          if(B < min_B)min_B = B;
        }
      ave_B += B;
    }
  ave_B /= S.get_number_of_modeled_particles();
  std::cout << std::endl << "min / max / average of temperature factors : " << min_B << " " << max_B << " " << ave_B << std::endl;
  //! [temp-factor]

  //! [collect-backbone]
  //Collect the CA, C and N in the backbone
  std::vector<Polypeptide_chain_representation::Atom> cas, cs, ns;
  for(Polypeptide_chain_representation::Back_bone_iterator it = P.back_bone_begin(); it != P.back_bone_end(); it++)
    {
      std::string atom_name = (*it).atom_name();
      if(atom_name.compare("CA") == 0)    cas.push_back(*it);
      else if(atom_name.compare("C") == 0) cs.push_back(*it);
      else if(atom_name.compare("N") == 0) ns.push_back(*it);
    }
  std::cout << std::endl  << "Found in the backbone : " << cas.size() << " CA, " << cs.size() << " C, " << ns.size() << " N." << std::endl;
  //! [collect-backbone]

  //XRT: Commented out while I carry out some tests
  /*
  //! [count-residues]
  //Count the residues of each type
  std::cout << std::endl << "Number of residues of each type : " << std::endl;
  std::map<std::string, std::size_t> res_names;
  for(std::size_t i = 0; i < cas.size(); i++)
    {
      std::string res_name = S.get_graph()[cas[i]].res_name;
      std::map<std::string, std::size_t>::iterator find = res_names.find(res_name);
      if(find == res_names.end())
	find = res_names.insert(std::make_pair(res_name, 0)).first;
      find->second++;	
    }
  for(std::map<std::string, std::size_t>::const_iterator it = res_names.begin(); it != res_names.end(); it++)
    std::cout << it->first << " : " << it->second << std::endl;
  //! [count-residues]

  //! [com]
  //Compute the center of mass of the CA
  double x = 0, y = 0, z = 0;
  for(std::size_t i = 0; i < cas.size(); i++)
    {
      Covalent_structure::Particle_rep p = cas[i];
      x += S.get_x(C, p); y += S.get_y(C, p); z += S.get_z(C, p);
    }
  x /= cas.size(); y /= cas.size(); z /= cas.size();
  std::cout  << std::endl << "Center of mass of CA : (" << x << ", " << y << ", " << z << ")" << std::endl;
  //! [com]
  
  //! [move-atoms]
  //Add two angstrom towards the direction of COM of CA
  Conformation T(C.begin(), C.end());
  for(Covalent_structure::Particles_iterator it = S.particles_begin(); it != S.particles_end(); it++)
    {
      Covalent_structure::Particle_rep p = *it;
      double vx = x - S.get_x(C, p);
      double vy = y - S.get_y(C, p);
      double vz = z - S.get_z(C, p);
      double N = std::sqrt(vx*vx + vy*vy + vz*vz);
      S.get_x(T, p) = S.get_x(C, p)+vx/N*2;
      S.get_y(T, p) = S.get_y(C, p)+vy/N*2;
      S.get_z(T, p) = S.get_z(C, p)+vz/N*2;
    }

  double d = 0;
  for(std::size_t i = 0; i < C.size()/3; i++)
    {
      double vx = T[3*i] - C[3*i];
      double vy = T[3*i+1] - C[3*i+1];
      double vz = T[3*i+2] - C[3*i+2];
      d += std::sqrt(vx*vx + vy*vy + vz*vz);
    }
  d /= C.size()/3;
  std::cout << std::endl  << "Average distance between atoms of C and T : " << d << std::endl;
  //! [move-atoms]
  
  //! [int-coords]
  //Compute internal coordinates :
  Internal_coordinates ic;
  Covalent_structure::Bond_rep bond = *S.bonds_begin();
  double bond_length = ic.get_distance(C, S, S.get_particles(bond).first, S.get_particles(bond).second);
  std::cout  << std::endl << "Bond length :" << bond_length << std::endl;
  
  Covalent_structure::Bond_angle_rep bangle = *S.bond_angles_begin();
  double valence_angle = ic.get_valence_angle(C, S, bangle);
  std::cout << "Valence angle :" << valence_angle << std::endl;
  
  Covalent_structure::Torsion_angle_rep tangle = *S.dihedral_angles_begin();
  double torsion_angle = ic.get_torsion_angle(C, S, tangle);
  std::cout << "Torsion angle :" << torsion_angle << std::endl;
  //! [int-coords]
  */  
  return 0;
}
