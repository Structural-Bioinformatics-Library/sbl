#include <iostream>
#include <sstream>
#include <iterator>
#include <algorithm>

//! [includes]
#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>

#include <SBL/CSB/Particle_info_for_proteins.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
#include <SBL/CSB/Polypeptide_chain_representation.hpp>
#include <SBL/CSB/Protein_representation.hpp>

#include <SBL/IO/Protein_representation_loader.h>
//! [includes]

//! [typedefs]
typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>                               Particle_traits;
typedef typename Particle_traits::Molecular_system                                        Molecular_system;
typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>                           Particle_info;
typedef SBL::CSB::T_Particle_info_traits<Particle_info>                                   Particle_info_traits;

typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                           Covalent_structure;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure> Covalent_structure_builder;

typedef std::vector<double>                                                               Conformation;

typedef SBL::CSB::T_Molecular_primitive_internal_coordinates<Conformation, Covalent_structure> Internal_coordinates;

typedef SBL::CSB::T_Polypeptide_chain_representation<Particle_traits, Covalent_structure, Conformation> Polypeptide_chain_representation;

typedef SBL::CSB::T_Protein_representation<Polypeptide_chain_representation> Protein_representation;

typedef SBL::IO::T_Protein_representation_loader<Protein_representation> Protein_representation_loader;
//! [typedefs]

int main(int argc, char *argv[])
{
  if(argc < 2) {
    return -1;
  }

  //! [loading]   
  //Loads the covalent structure and the conformation from a PDB file.
  Protein_representation_loader prl;
  Protein_representation_loader::Molecular_covalent_structure_loader& mcsl = prl.get_molecular_covalent_structure_loader();
  mcsl.set_loaded_file_paths({argv[1]});
  mcsl.set_loaded_occupancy_mode(SBL::IO::Occ_pol::OP_NONE);
  mcsl.set_loaded_hydrogens(true);
  bool b = prl.load(true, std::cout);
  if(!b) {
    return -1;
  }

  Protein_representation& prot = (*prl.get_protein_representations()[0]);

  for(Protein_representation::Polypeptide_chains_iterator it = prot.chains_begin(); it != prot.chains_end(); ++it){
    Polypeptide_chain_representation& P = it->second;
    //! [loading]

    //! [count-elements]
    //Count the number of elements of each type :
    //Compute min / max / average of temperature factors :
    double min_B = 0, max_B = 0, ave_B = 0;
    std::cout << std::endl << "Number of elements of each type : " << std::endl;
    std::map<std::string, std::size_t> elements;
    for(Polypeptide_chain_representation::Atoms_iterator it = P.atoms_begin(); it != P.atoms_end(); ++it)
    {
      //counting elements
      std::string element = (*it).element();
      std::map<std::string, std::size_t>::iterator find = elements.find(element);
      if(find == elements.end())
        find = elements.insert(std::make_pair(element, 0)).first;
      find->second++;

      //temp factor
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
    ave_B /= P.get_number_of_embedded_particles();
    for(std::map<std::string, std::size_t>::const_iterator it = elements.begin(); it != elements.end(); ++it)
      std::cout << it->first << " : " << it->second << std::endl;
    std::cout << std::endl << "min / max / average of temperature factors : " << min_B << " " << max_B << " " << ave_B << std::endl;
    //! [count-elements]

    //! [collect-backbone]
    //Collect the CA, C and N in the backbone
    std::vector<Polypeptide_chain_representation::Atom> cas, cs, ns;
    for(Polypeptide_chain_representation::Backbone_iterator it = P.backbone_begin(); it != P.backbone_end(); ++it)
    {
      std::string atom_name = (*it).atom_name();
      if(atom_name.compare("CA") == 0)    cas.push_back(*it);
      else if(atom_name.compare("C") == 0) cs.push_back(*it);
      else if(atom_name.compare("N") == 0) ns.push_back(*it);
    }
    std::cout << std::endl  << "Found in the backbone : " << cas.size() << " CA, " << cs.size() << " C, " << ns.size() << " N." << std::endl;
    //! [collect-backbone]

    //! [collect-backbone-cc]
    //Collect the CA, C and N in the backbone
    for(std::size_t i = 0; i < P.get_number_of_components(); i++)
    {
      cas.clear();cs.clear();ns.clear();
      for(Polypeptide_chain_representation::Backbone_iterator it = P.backbone_begin(i); it != P.backbone_end(i); ++it)
	    {
	      std::string atom_name = (*it).atom_name();
	      if(atom_name.compare("CA") == 0)    cas.push_back(*it);
	      else if(atom_name.compare("C") == 0) cs.push_back(*it); 
	      else if(atom_name.compare("N") == 0) ns.push_back(*it);
	    }
      std::cout << std::endl  << "Found in the backbone between residues " << P.get_first_residue(i).residue_sequence_number() << P.get_first_residue(i).insertion_code() << " and " <<  P.get_last_residue(i).residue_sequence_number() << P.get_last_residue(i).insertion_code()<<  ": " << cas.size() << " CA, " << cs.size() << " C, " << ns.size() << " N." << std::endl;
    }
    //! [collect-backbone-cc]

    //! [count-residues]
    //Count the residues of each type
    std::cout << std::endl << "Number of residues of each type : " << std::endl;
    std::map<std::string, std::size_t> res_names;

    for(Polypeptide_chain_representation::Residues_iterator it = P.residues_begin(); it != P.residues_end(); ++it)
    {
      std::string res_name = it->residue_name();
      std::map<std::string, std::size_t>::iterator find = res_names.find(res_name);
      if(find == res_names.end())
        find = res_names.insert(std::make_pair(res_name, 0)).first;
      find->second++;
    }

    for(std::map<std::string, std::size_t>::const_iterator it = res_names.begin(); it != res_names.end(); ++it)
      std::cout << it->first << " : " << it->second << std::endl;
    //! [count-residues]

    //! [com]
    //Compute the center of mass of the CA
    double x = 0, y = 0, z = 0, num_calphas = 0;
    for(Polypeptide_chain_representation::Calpha_iterator it = P.calphas_begin(); it != P.calphas_end(); ++it)
    {
      x += P.get_x(*it); y += P.get_y(*it); z += P.get_z(*it);
      num_calphas++;
    }
    x /= num_calphas; y /= num_calphas; z /= num_calphas;
    Polypeptide_chain_representation::Point_3 com = P.compute_heavy_atoms_center_of_mass();
    std::cout  << std::endl << "Center of mass of CA : (" << x << ", " << y << ", " << z << ")" << std::endl;
    std::cout << std::endl << "Center of mass of Heavy atoms: (" << com.x() << ", " << com.y() << ", " << com.z() << ")" << std::endl;
    //! [com]

    //! [move-atoms]
    //Translate the protein two angstroms in the x direction
    for(Polypeptide_chain_representation::Atoms_iterator it = P.atoms_begin(); it != P.atoms_end(); ++it)
      P.get_x(*it) += 2;

    Polypeptide_chain_representation::Point_3 new_com = P.compute_heavy_atoms_center_of_mass();
    double distance = CGAL::sqrt(CGAL::squared_distance(com, new_com));
    std::cout << "Distance between new and old center of mass: " << distance << std::endl;
    //! [move-atoms]

    //! [int-coords]
    //Compute internal coordinates :
    double mean_length = 0, num_bonds = 0;
    for(Polypeptide_chain_representation::Bond_iterator it = P.bonds_begin(); it != P.bonds_end(); ++it)
    {
      mean_length += (*it).get_bond_length();
      num_bonds++;
    }
    std::cout << "Mean bond length: " << (mean_length/num_bonds) << std::endl;

    double mean_valence_angle = 0, num_angles = 0;
    for(Polypeptide_chain_representation::Bond_angle_iterator it = P.bond_angles_begin(); it != P.bond_angles_end(); ++it)
    {
      mean_valence_angle +=  (*it).get_valence_angle();
      num_angles++;
    }
    std::cout << "Mean valence angle: " << (mean_valence_angle/num_angles) << std::endl;

    double mean_dihedral_angle = 0;
    num_angles = 0;
    for(Polypeptide_chain_representation::Dihedral_angle_iterator it = P.dihedral_angles_begin(); it != P.dihedral_angles_end(); ++it)
    {
      mean_dihedral_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
    std::cout << "Mean dihedral angle: " << (mean_dihedral_angle/num_angles) << std::endl;
  
    double mean_phi_angle = 0;
    num_angles = 0;
    for(Polypeptide_chain_representation::Phi_iterator it = P.phi_angles_begin(); it != P.phi_angles_end(); ++it)
    {
      mean_phi_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
    std::cout << "Mean phi angle: " << (mean_phi_angle/num_angles) << std::endl;

    double mean_psi_angle = 0;
    num_angles = 0;
    for(Polypeptide_chain_representation::Psi_iterator it = P.psi_angles_begin(); it != P.psi_angles_end(); ++it) {
      mean_psi_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
    std::cout << "Mean psi angle: " << (mean_psi_angle/num_angles) << std::endl;

    double mean_omega_angle = 0;
    num_angles = 0;
    for(Polypeptide_chain_representation::Omega_iterator it = P.omega_angles_begin(); it != P.omega_angles_end(); ++it) {
      mean_omega_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }

    std::cout << "Mean omega angle: " << (mean_omega_angle/num_angles) << std::endl;
    //! [int-coords]

    //! [dihedral-per-residue]
    std::cout << "Residue 5" << " has Phi angle: " << P.get_phi_angle(5)
              << ", Psi angle: " << P.get_psi_angle(5)
              << " and Omega angle: " << P.get_omega_angle(5)
              << std::endl;
    //! [dihedral-per-residue]
  }
  return 0;

}
