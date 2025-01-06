//! \sbl_add_program_to_Applications{sbl-biomolecule-info.exe}, Loads a PDB file and prints a number of statistics about the loaded polypeptidei and/or polynucleotide chains, Protein_representation, Nucleic_acid_representation}

#include <iostream>
#include <sstream>
#include <iterator>
#include <algorithm>
#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>

/*
#include <SBL/CSB/Particle_info_for_biomolecules.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
**/

// The biomols builder, which handles both proteins and NA
#include <SBL/CSB/Molecular_covalent_structure_builder_biomolecules.hpp>
// The loader parameterized by the builder
#include <SBL/IO/Molecular_covalent_structure_loader.hpp>

#include <SBL/IO/Protein_representation_loader.hpp>
#include <SBL/IO/Nucleic_acid_representation_loader.hpp>
#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
#include <SBL/CSB/Polypeptide_chain_representation.hpp>
#include <SBL/CSB/Polynucleotide_chain_representation.hpp>
#include <SBL/CSB/Protein_representation.hpp>
#include <SBL/CSB/Nucleic_acid_representation.hpp>
#include <SBL/CSB/Conformation_traits_vector.hpp>

typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>                               Particle_traits;
typedef typename Particle_traits::Molecular_system                                        Molecular_system;
typedef SBL::CSB::T_Particle_info_for_biomolecules<Particle_traits>                       Particle_info;
typedef SBL::CSB::T_Particle_info_traits<Particle_info>                                   Particle_info_traits;

typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                           Covalent_structure;
//typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure> Covalent_structure_builder

typedef std::vector<double>                                                               Conformation;
typedef SBL::CSB::T_Molecular_primitive_internal_coordinates<Conformation, Covalent_structure>  Internal_coordinates;

typedef SBL::CSB::T_Polypeptide_chain_representation <Particle_traits, Covalent_structure, Conformation>   Polypeptide_chain_representation;
typedef SBL::CSB::T_Protein_representation<Polypeptide_chain_representation>              Protein_representation;
typedef SBL::IO::T_Protein_representation_loader<Protein_representation>                  Protein_rep_loader;

typedef SBL::CSB::T_Polynucleotide_chain_representation <Particle_traits, Covalent_structure, Conformation>   Polynucleotide_chain_representation;
typedef SBL::CSB::T_Nucleic_acid_representation<Polynucleotide_chain_representation>      Nucleic_acid_representation;
typedef SBL::IO::T_Nucleic_acid_representation_loader<Nucleic_acid_representation>        Nucleic_acid_rep_loader;


void parse_command_line(int argc, char *argv[], Protein_rep_loader& loader, Nucleic_acid_rep_loader& naloader)
{
  boost::program_options::options_description description("Options");

  bool help = false;
  
  description.add_options()
    ("help,h", boost::program_options::bool_switch(&help)->implicit_value(true)->default_value(false), "Print this help message");

  // CHR calling both add_options() for both loader and naloader gives a boost program_options error. Not sure what's being done with these program options
  description.add(loader.add_options());
  //description.add(naloader.add_options());
  
  boost::program_options::variables_map vm; 
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);

  // CHR Print command-line options
  for (int i = 0; i < argc; ++i)
  {
        std::cout << "argv[" << i << "]: " << argv[i] << std::endl;
  }

  if(argc == 1 || help)
    {
      std::cout << description << std::endl;
      exit(EXIT_SUCCESS);
    }
}


void stats_chain(Polypeptide_chain_representation& P){

  std::cout << std::endl << "Statistics over chain " << P.get_chain_id() << std::endl;
  
  std::cout << "Found " << P.get_number_of_components() << " connected component(s) in the chain" << std::endl;
      
  //Count the number of elements of each type :
  //Compute min / max / average of temperature factors :
  double min_B = 0, max_B = 0, ave_B = 0;
  std::cout << std::endl << "-- Number of atoms of each type : " << std::endl;
  std::map<std::string, std::size_t> elements;
  for(Polypeptide_chain_representation::Atoms_iterator it = P.atoms_begin(); it != P.atoms_end(); it++)
    {
      if((*it).is_hetatm())
	std::cout << SBL::PDB::get_atom_pdb_reduced_format(*it) << std::endl;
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
  for(std::map<std::string, std::size_t>::const_iterator it = elements.begin(); it != elements.end(); it++)
    std::cout << "-- -- " << it->first << " : " << it->second << std::endl;
  std::cout << "-- -- min / max / average of temperature factors : " << min_B << " " << max_B << " " << ave_B << std::endl;

  //Collect the CA, C and N in the backbone
  std::vector<Polypeptide_chain_representation::Atom> cas, cs, ns;
  for(Polypeptide_chain_representation::Backbone_iterator it = P.backbone_begin(); it != P.backbone_end(); it++)
    {
      std::string atom_name = (*it).atom_name();
      if(atom_name.compare("CA") == 0)    cas.push_back(*it);
      else if(atom_name.compare("C") == 0) cs.push_back(*it); 
      else if(atom_name.compare("N") == 0) ns.push_back(*it);
    }
  std::cout << "-- -- Found in the backbone between resids " << P.get_first_residue().residue_sequence_number() << P.get_first_residue().insertion_code() << " and " <<  P.get_last_residue().residue_sequence_number() << P.get_last_residue().insertion_code()<<  ": " << cas.size() << " CA, " << cs.size() << " C, " << ns.size() << " N." << std::endl;
  if(P.get_number_of_components() > 1)
    for(std::size_t i = 0; i < P.get_number_of_components(); i++)
      {
	cas.clear();
	cs.clear();
	ns.clear();
	for(Polypeptide_chain_representation::Backbone_iterator it = P.backbone_begin(i); it != P.backbone_end(i); it++)
	  {
	    std::string atom_name = (*it).atom_name();
	    if(atom_name.compare("CA") == 0)    cas.push_back(*it);
	    else if(atom_name.compare("C") == 0) cs.push_back(*it); 
	    else if(atom_name.compare("N") == 0) ns.push_back(*it);
	  }
	std::cout << "-- -- Found in the component between resids " << P.get_first_residue(i).residue_sequence_number() << P.get_first_residue(i).insertion_code() << " and " <<  P.get_last_residue(i).residue_sequence_number() << P.get_last_residue(i).insertion_code()<<  ": " << cas.size() << " CA, " << cs.size() << " C, " << ns.size() << " N." << std::endl;
      }

  //Count the residues of each type
  std::cout << std::endl << "-- Number of residues of each type : " << std::endl;
  std::map<std::string, std::size_t> res_names;

  for(Polypeptide_chain_representation::Residues_iterator it = P.residues_begin(); it != P.residues_end(); it++)
    {
      std::string res_name = it->residue_name();
      // unsigned resid = it->residue_sequence_number();
      std::map<std::string, std::size_t>::iterator find = res_names.find(res_name);
      if(find == res_names.end())
        find = res_names.insert(std::make_pair(res_name, 0)).first;
      find->second++;	
    }
  for(std::map<std::string, std::size_t>::const_iterator it = res_names.begin(); it != res_names.end(); it++)
    std::cout << "-- -- " << it->first << " : " << it->second << std::endl;
  std::cout << "Num residues: " << P.get_number_of_residues() << "\n";

  //Compute the center of mass of the CA
  std::cout << std::endl << "-- Geometric statistics :" << std::endl;
  double x = 0, y = 0, z = 0, num_calphas = 0;
  for(Polypeptide_chain_representation::Calpha_iterator it = P.calphas_begin(); it != P.calphas_end(); it++)
    {
      x += P.get_x(*it); y += P.get_y(*it); z += P.get_z(*it);
      num_calphas++;
    }
  x /= num_calphas; y /= num_calphas; z /= num_calphas;
  Polypeptide_chain_representation::Point_3 com = P.compute_heavy_atoms_center_of_mass();
  std::cout << "-- -- Center of mass of CA : (" << x << ", " << y << ", " << z << ")" << std::endl;
  std::cout << "-- -- Center of mass of Heavy atoms: (" << com.x() << ", " << com.y() << ", " << com.z() << ")" << std::endl;

  //Translate the protein two angstroms in the x direction
  for(Polypeptide_chain_representation::Atoms_iterator it = P.atoms_begin(); it != P.atoms_end(); it++)
    P.get_x(*it) += 2;

  Polypeptide_chain_representation::Point_3 new_com = P.compute_heavy_atoms_center_of_mass();
  double distance = CGAL::sqrt(CGAL::squared_distance(com, new_com));
  std::cout << "-- -- Distance between new and old center of mass: " << distance << std::endl;

  //Compute internal coordinates :
  double mean_length = 0, num_bonds = 0;
  for(Polypeptide_chain_representation::Bond_iterator it = P.bonds_begin(); it != P.bonds_end(); it++)
    {
      mean_length += (*it).get_bond_length();
      num_bonds++;
    }
  std::cout << "-- -- Mean bond length: " << (mean_length/num_bonds) << std::endl;

  double mean_valence_angle = 0, num_angles = 0;
  for(Polypeptide_chain_representation::Bond_angle_iterator it = P.bond_angles_begin(); it != P.bond_angles_end(); it++)
    {
      mean_valence_angle +=  (*it).get_valence_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean valence angle: " << (mean_valence_angle/num_angles) << std::endl;

  double angle = 0;
  double mean_dihedral_angle = 0;
  num_angles = 0;
  for(Polypeptide_chain_representation::Dihedral_angle_iterator it = P.dihedral_angles_begin(); it != P.dihedral_angles_end(); it++)
    {
      mean_dihedral_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean dihedral angle: " << (mean_dihedral_angle/num_angles) << std::endl;
   
  // ====>
  // CHR Use Is_Chosen_angle to create a predicate "chosen_angle" to parameterize chosen_angle_iterator
  //
  // Test: default behavior should reproduce average over Phi_angle_iterator 
  
  double new_mean_value = 0;

  // Define predicate 'chosen_angle' for the desired dihedral angle
  // class Polypeptide_chain_representation::Is_Chosen_angle chosen_angle = Polypeptide_chain_representation::Is_Chosen_angle(SBL::CSB::P_phi);
  Polypeptide_chain_representation::Is_Chosen_angle choose_phi(SBL::CSB::P_phi);
  
  num_angles = 0;
  for(Polypeptide_chain_representation::Chosen_angle_iterator it = P.chosen_angles_begin(choose_phi); it != P.chosen_angles_end(choose_phi); it++)
    {
      angle = (*it).get_dihedral_angle();
      //std::cout << angle << std::endl;
      new_mean_value +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Test: Should match mean phi angle: " << (new_mean_value/num_angles) << std::endl;

  //
  // CHR
  // <====

  double mean_phi_angle = 0;
  num_angles = 0;
  for(Polypeptide_chain_representation::Phi_iterator it = P.phi_angles_begin(); it != P.phi_angles_end(); it++)
    {
      angle = (*it).get_dihedral_angle();
	  //std::cout << angle << std::endl;
      mean_phi_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean phi angle: " << (mean_phi_angle/num_angles) << std::endl;

  double mean_psi_angle = 0;
  num_angles = 0;
  for(Polypeptide_chain_representation::Psi_iterator it = P.psi_angles_begin(); it != P.psi_angles_end(); it++)
    {
      angle = (*it).get_dihedral_angle();
	  //std::cout << angle << std::endl;
      mean_psi_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean psi angle: " << (mean_psi_angle/num_angles) << std::endl;

  double mean_omega_angle = 0;
  num_angles = 0;
  for(Polypeptide_chain_representation::Omega_iterator it = P.omega_angles_begin(); it != P.omega_angles_end(); it++)
    {
      angle = (*it).get_dihedral_angle();
	  //std::cout << angle << std::endl;
      mean_omega_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }

  std::cout << "-- -- Mean omega angle: " << (mean_omega_angle/num_angles) << std::endl;

}
 

int main(int argv, char** argc){
  
  Protein_rep_loader loader;
  Nucleic_acid_rep_loader naloader;
  parse_command_line(argv, argc, loader, naloader);
  bool b = loader.load(true, std::cout);
  if(!b)
    return -1;
  //bool b = naloader.load(true, std::cout);
  //if(!b)
  //  return -1;

  
  Protein_representation& prot = *(loader.get_protein_representations()[0]);

  for(Protein_representation::Polypeptide_chains_iterator
	it = prot.chains_begin(); it != prot.chains_end(); it++)
    stats_chain(it->second);
 

  return 0;

}

