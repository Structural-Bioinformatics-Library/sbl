//! \sbl_add_program_to_Applications{sbl-protein-info.exe, Loads a PDB file and prints a number of statistics about the loaded polypetidic chains, Protein_representation}

#include <iostream>
#include <sstream>
#include <iterator>
#include <algorithm>
#include <math.h>

// The biomols builder, which handles both proteins and NA
#include <SBL/CSB/Molecular_covalent_structure_builder_biomolecules.hpp>
// The loader parameterized by the builder
#include <SBL/IO/Molecular_covalent_structure_loader.hpp>

#include <SBL/IO/Protein_representation_loader.hpp>
#include <SBL/IO/Nucleic_acid_representation_loader.hpp>

#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>

// From Atom to Protein
#include <SBL/CSB/Protein_representation_instantiations.hpp>
#include <SBL/CSB/Nucleic_acid_representation_instantiations.hpp>

typedef SBL::CSB::Protein_representation_HIT                                   Protein_representation;
typedef SBL::CSB::Protein_loader_HIT                                           Protein_loader;
typedef typename Protein_representation::Molecular_system                      Molecular_system;
typedef typename Protein_representation::Polypeptide_chain                     Polypeptide_chain;
typedef typename Protein_representation::Conformation_type                     Conformation;

typedef SBL::CSB::Nucleic_acid_representation_HIT                              Nucleic_acid_representation;
typedef SBL::CSB::Nucleic_acid_loader_HIT                                      Nucleic_acid_loader;
typedef typename Nucleic_acid_representation::Polynucleotide_chain             Polynucleotide_chain;

// If needed these must be specified differently for Polypeptide_chain and Nucleotide_chaib
//typedef typename Molecular_system::Residue                                     Residue;
//typedef typename Molecular_system::Secondary_structure_element                 SSE;
//typedef typename Molecular_system::Model                                       Molecular_model;
//
//typedef typename Polypeptide_chain::Residue                                    Residue;
//typedef typename Polypeptide_chain::Particle_traits                            Particle_traits;
//typedef typename Polypeptide_chain::Molecular_covalent_structure               Covalent_structure;
//
//typedef typename Covalent_structure::Particles_iterator                        Particles_iterator;
//
//typedef typename Particle_traits::Particle_type                                Atom;


// chr templates this function-- my first *de novo* template!
template <class Tloader>
void parse_command_line(int argc, char *argv[], Tloader& loader)
{
  boost::program_options::options_description description("Options");

  bool help = false;
  
  description.add_options()
    ("help,h", boost::program_options::bool_switch(&help)->implicit_value(true)->default_value(false), "Print this help message");

  description.add(loader.add_options());
  
  boost::program_options::variables_map vm; 
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);

  if(argc == 1 || help)
    {
      std::cout << description << std::endl;
      exit(EXIT_SUCCESS);
    }
}

double to_degrees(double angle){
  if (angle < M_PI) return angle/M_PI * 180;
  return -(2*M_PI-angle)/M_PI*180;
}

void stats_protein_residue(Polypeptide_chain& P, Polypeptide_chain::Residue& res){

  int i = 0;
  std::cout << "Residue " << res.residue_name() << " sequence number is "  << res.residue_sequence_number() << "\n";
  for (Polypeptide_chain::Residue_atoms_iterator it = P.atoms_begin(res); it != P.atoms_end(res); it++){
    auto at = *it;
    std::cout << "Atom-in-residue: " << i++ << " " << at.atom_serial_number()  << " " << at.atom_name() << std::endl;
  }

  // Calculate standard backbone and sidechain angles using predefined residue backbone and sidechain functions
  // backbone
  unsigned resid = res.residue_sequence_number();
  double phi = resid != P.get_first_residue().residue_sequence_number() ? to_degrees(P.get_phi_angle(res).second) : -1;
  double psi = resid != P.get_last_residue().residue_sequence_number() ? to_degrees(P.get_psi_angle(res).second) : -1;
  double omega = resid != P.get_last_residue().residue_sequence_number() ? to_degrees(P.get_omega_angle_Cter(res).second) : -1;
  std::cout << "phi psi omega:" << phi << " " << psi << " " << omega << "\n";

  // sidechain
  int j = 0;
  Polypeptide_chain::Chi_iterator itb = P.chi_angles_begin(res), ite = P.chi_angles_end(res); 
  for(; itb != ite; itb++)
    std::cout << "Chi " << ++j << " : " << to_degrees( (*itb).get_dihedral_angle() ) << "\n";
  std::cout << "\n";

}

template <typename T_linear_chain>
bool is_polypeptide(T_linear_chain& P){
  typename T_linear_chain::Residues_iterator it = P.residues_begin();
  std::string res_name = it->residue_name();
  std::cout << "First residue name " << res_name << " of size " << res_name.size() << " test is " << (res_name.size() == 3) << std::endl;
  return res_name.size() == 3;
} 

void stats_polypeptide_chain(Polypeptide_chain& P){

  std::cout << std::endl << "Statistics over polypeptide chain " << P.get_chain_id() << std::endl;
  
  std::cout << "Found " << P.get_number_of_components() << " connected component(s) in the chain" << std::endl;
      
  //Count the number of elements of each type :
  //Compute min / max / average of temperature factors :
  double min_B = 0, max_B = 0, ave_B = 0;
  std::cout << std::endl << "-- Number of atoms of each type : " << std::endl;
  std::map<std::string, std::size_t> elements;
  for(Polypeptide_chain::Atoms_iterator it = P.atoms_begin(); it != P.atoms_end(); it++)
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

  std::cout << std::endl << "-- Calculate number of residues of each type : " << std::endl;
  std::map<std::string, std::size_t> res_names;
  for(Polypeptide_chain::Residues_iterator it = P.residues_begin(); it != P.residues_end(); it++)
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

  //Collect the CA, C and N in the backbone
  std::vector<Polypeptide_chain::Atom> cas, cs, ns;
  for(Polypeptide_chain::Backbone_iterator it = P.backbone_begin(); it != P.backbone_end(); it++)
    {
      //std::cerr << "debug " << P.get_chain_id() << " " << (*it).residue_sequence_number() << " " << (*it).atom_name() << "\n";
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
	for(Polypeptide_chain::Backbone_iterator it = P.backbone_begin(i); it != P.backbone_end(i); it++)
	  {
	    std::string atom_name = (*it).atom_name();
	    if(atom_name.compare("CA") == 0)    cas.push_back(*it);
	    else if(atom_name.compare("C") == 0) cs.push_back(*it); 
	    else if(atom_name.compare("N") == 0) ns.push_back(*it);
	  }
	std::cout << "-- -- Found in the component between resids " << P.get_first_residue(i).residue_sequence_number() << P.get_first_residue(i).insertion_code() << " and " <<  P.get_last_residue(i).residue_sequence_number() << P.get_last_residue(i).insertion_code()<<  ": " << cas.size() << " CA, " << cs.size() << " C, " << ns.size() << " N." << std::endl;
      }

  //Compute the center of mass of the CA
  std::cout << std::endl << "-- Geometric statistics :" << std::endl;
  double x = 0, y = 0, z = 0, num_calphas = 0;
  for(Polypeptide_chain::Calpha_iterator it = P.calphas_begin(); it != P.calphas_end(); it++)
    {
      x += P.get_x(*it); y += P.get_y(*it); z += P.get_z(*it);
      num_calphas++;
    }
  x /= num_calphas; y /= num_calphas; z /= num_calphas;
  Polypeptide_chain::Point_3 com = P.compute_heavy_atoms_center_of_mass();
  std::cout << "-- -- Center of mass of CA : (" << x << ", " << y << ", " << z << ")" << std::endl;
  std::cout << "-- -- Center of mass of Heavy atoms: (" << com.x() << ", " << com.y() << ", " << com.z() << ")" << std::endl;

  //Translate the protein two angstroms in the x direction
  for(Polypeptide_chain::Atoms_iterator it = P.atoms_begin(); it != P.atoms_end(); it++)
    P.get_x(*it) += 2;

  Polypeptide_chain::Point_3 new_com = P.compute_heavy_atoms_center_of_mass();
  double distance = CGAL::sqrt(CGAL::squared_distance(com, new_com));
  std::cout << "-- -- Distance between new and old center of mass: " << distance << std::endl;

  //Compute internal coordinates using iterators over all of them :
  double mean_length = 0, num_bonds = 0;
  for(Polypeptide_chain::Bond_iterator it = P.bonds_begin(); it != P.bonds_end(); it++)
    {
      mean_length += (*it).get_bond_length();
      num_bonds++;
    }
  std::cout << "-- -- Mean bond length: " << (mean_length/num_bonds) << std::endl;

  double mean_valence_angle = 0, num_angles = 0;
  for(Polypeptide_chain::Bond_angle_iterator it = P.bond_angles_begin(); it != P.bond_angles_end(); it++)
    {
      mean_valence_angle +=  (*it).get_valence_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean valence angle: " << (mean_valence_angle/num_angles) << std::endl;

  double mean_dihedral_angle = 0;
  num_angles = 0;
  for(Polypeptide_chain::Dihedral_angle_iterator it = P.dihedral_angles_begin(); it != P.dihedral_angles_end(); it++)
    {
      mean_dihedral_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean dihedral angle: " << (mean_dihedral_angle/num_angles) << std::endl;

  // Calculate stats by residue
  std::cout << std::endl << "-- Statistics using residue-based functions : " << std::endl;
  for(Polypeptide_chain::Residues_iterator it = P.residues_begin(); it != P.residues_end(); it++)
    {
      // example: angles of Arginine 368 of chain A in 3C7B; see PNAS paper Phisical checkup
      //if (it->residue_sequence_number() == 368)
	  stats_protein_residue(P, *it);
    }

  // Calculate mean phi angle by iterating over residues
  double mean_angle;
  mean_angle = 0; num_angles = 0;
  for(Polypeptide_chain::Residues_iterator it = P.residues_begin(); it != P.residues_end(); it++)
    {
      Polypeptide_chain::Residue& res = *it;
      unsigned resid = res.residue_sequence_number();
      mean_angle += resid != P.get_first_residue().residue_sequence_number() ? P.get_phi_angle(res).second : 0;
      num_angles += resid != P.get_first_residue().residue_sequence_number() ? 1 : 0;
    }
  std::cout << "-- -- Mean phi angle (iterating over residues): " << to_degrees((mean_angle/num_angles)) << std::endl;

  // Calculate mean phi by using a Phi_iterator (Psi_iterator, Omega_iterator):
  mean_angle = 0; num_angles = 0;
  for(Polypeptide_chain::Phi_iterator it = P.phi_angles_begin(); it != P.phi_angles_end(); it++)
    {
      mean_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean phi angle (Phi_iterator): should match preceding " << to_degrees((mean_angle/num_angles)) << std::endl;

  // Iterate over phis by using a 'Chosen_angle_iterator' which is a Dihedral_angle_iterator filtered using P_phi as chosen_angle
  Polypeptide_chain::Is_Chosen_angle chosen_angle(SBL::CSB::P_phi);
  mean_angle = 0; num_angles = 0;
  for(Polypeptide_chain::Chosen_angle_iterator it = P.chosen_angles_begin(chosen_angle); it != P.chosen_angles_end(chosen_angle); it++){
      mean_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean phi angle (Chosen_angle_iterator): should match preceding " << to_degrees((mean_angle/num_angles)) << std::endl;
  
  mean_angle = 0; num_angles = 0;
  for(Polypeptide_chain::Psi_iterator it = P.psi_angles_begin(); it != P.psi_angles_end(); it++){
      mean_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean psi angle (Psi_iterator) " << to_degrees((mean_angle/num_angles)) << std::endl;

  Polypeptide_chain::Is_Chosen_angle choose_psi(SBL::CSB::P_psi);
  mean_angle = 0; num_angles = 0;
  for(Polypeptide_chain::Chosen_angle_iterator it = P.chosen_angles_begin(choose_psi); it != P.chosen_angles_end(choose_psi); it++){
      mean_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean psi angle (Chosen_angle_iterator): should match preceding " << to_degrees((mean_angle/num_angles)) << std::endl;
  
  mean_angle = 0; num_angles = 0;
  for(Polypeptide_chain::Omega_iterator it = P.omega_angles_begin(); it != P.omega_angles_end(); it++)
    {
      //angle = (*it).get_dihedral_angle();
      //std::cout << angle << std::endl;
      //mean_omega_angle +=  angle;
      mean_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean omega angle (Psi_iterator) " << to_degrees((mean_angle/num_angles)) << std::endl;
  
  Polypeptide_chain::Is_Chosen_angle choose_omega(SBL::CSB::P_omega);
  mean_angle = 0; num_angles = 0;
  for(Polypeptide_chain::Chosen_angle_iterator it = P.chosen_angles_begin(choose_omega); it != P.chosen_angles_end(choose_omega); it++){
      mean_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean omega angle (Chosen_angle_iterator): should match preceding " << to_degrees((mean_angle/num_angles)) << std::endl;
}
 
void stats_nucleotide(Polynucleotide_chain& P, Polynucleotide_chain::Residue& res){

  int i = 0;
  std::cout << "Residue " << res.residue_name() << " sequence number is "  << res.residue_sequence_number() << "\n";
  for (Polynucleotide_chain::Residue_atoms_iterator it = P.atoms_begin(res); it != P.atoms_end(res); it++){
    auto at = *it;
    std::cout << "Atom-in-residue: " << i++ << " " << at.atom_serial_number()  << " " << at.atom_name() << std::endl;
  }

  // Calculate standard backbone and sidechain angles using predefined residue backbone and sidechain functions
  // backbone
  unsigned resid = res.residue_sequence_number();
  double alpha = resid != P.get_first_residue().residue_sequence_number() ? to_degrees(P.get_alpha_angle(res).second) : -1;
  double beta = resid != P.get_first_residue().residue_sequence_number() ? to_degrees(P.get_beta_angle(res).second) : -1;
  double gamma = resid != P.get_first_residue().residue_sequence_number() ? to_degrees(P.get_gamma_angle(res).second) : -1;
  double delta = resid != P.get_first_residue().residue_sequence_number() ? to_degrees(P.get_delta_angle(res).second) : -1;
  double epsilon = resid != P.get_first_residue().residue_sequence_number() ? to_degrees(P.get_epsilon_angle(res).second) : -1;
  double zeta = resid != P.get_first_residue().residue_sequence_number() ? to_degrees(P.get_zeta_angle_3prime(res).second) : -1;
  std::cout << "alpha beta gamma delta epsilon zeta:" << alpha << " " << beta << " " << gamma << " " << delta << " " << epsilon << " " << zeta << "\n";

  // sidechain
  int j = 0;
  Polynucleotide_chain::Chi_iterator itb = P.chi_angles_begin(res), ite = P.chi_angles_end(res); 
  for(; itb != ite; itb++)
    std::cout << "Chi " << ++j << " : " << to_degrees( (*itb).get_dihedral_angle() ) << "\n";
  std::cout << "\n";

}


void stats_polynucleotide_chain(Polynucleotide_chain& P){

  std::cout << std::endl << "Statistics over polynucleotide chain " << P.get_chain_id() << std::endl;
  
  std::cout << "Found " << P.get_number_of_components() << " connected component(s) in the chain" << std::endl;
      
  //Count the number of elements of each type :
  //Compute min / max / average of temperature factors :
  double min_B = 0, max_B = 0, ave_B = 0;
  std::cout << std::endl << "-- Number of atoms of each type : " << std::endl;
  std::map<std::string, std::size_t> elements;
  for(Polynucleotide_chain::Atoms_iterator it = P.atoms_begin(); it != P.atoms_end(); it++)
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

  std::cout << std::endl << "-- Calculate number of residues of each type : " << std::endl;
  std::map<std::string, std::size_t> res_names;
  for(Polynucleotide_chain::Residues_iterator it = P.residues_begin(); it != P.residues_end(); it++)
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

  //Collect various atoms in the backbone, here C4' atoms
  std::vector<Polynucleotide_chain::Atom> c4ps;
  for(Polynucleotide_chain::Backbone_iterator it = P.backbone_begin(); it != P.backbone_end(); it++)
    {
      //std::cerr << "debug " << P.get_chain_id() << " " << (*it).residue_sequence_number() << " " << (*it).atom_name() << "\n";
      std::string atom_name = (*it).atom_name();
      if(atom_name.compare("C4'") == 0)    c4ps.push_back(*it);
    }
  std::cout << "-- -- Found in the backbone between resids " << P.get_first_residue().residue_sequence_number() << P.get_first_residue().insertion_code() << " and " <<  P.get_last_residue().residue_sequence_number() << P.get_last_residue().insertion_code()<<  ": " << c4ps.size() << " C4' atoms." << std::endl;
  if(P.get_number_of_components() > 1)
    for(std::size_t i = 0; i < P.get_number_of_components(); i++)
      {
	c4ps.clear();
	for(Polynucleotide_chain::Backbone_iterator it = P.backbone_begin(i); it != P.backbone_end(i); it++)
	  {
	    std::string atom_name = (*it).atom_name();
        if(atom_name.compare("C4'") == 0)    c4ps.push_back(*it);
	  }
	std::cout << "-- -- Found in the component between resids " << P.get_first_residue(i).residue_sequence_number() << P.get_first_residue(i).insertion_code() << " and " <<  P.get_last_residue(i).residue_sequence_number() << P.get_last_residue(i).insertion_code()<<  ": " << c4ps.size() << " C4' atoms." << std::endl;
      }

  //Compute the center of mass of the stored atoms
  std::cout << std::endl << "-- Geometric statistics :" << std::endl;
  double x = 0, y = 0, z = 0, num_c4ps = 0;
  for(Polynucleotide_chain::C4p_iterator it = P.c4ps_begin(); it != P.c4ps_end(); it++)
    {
      x += P.get_x(*it); y += P.get_y(*it); z += P.get_z(*it);
      num_c4ps++;
    }
  x /= num_c4ps; y /= num_c4ps; z /= num_c4ps;
  Polynucleotide_chain::Point_3 com = P.compute_heavy_atoms_center_of_mass();
  std::cout << "-- -- Center of mass of C4' atoms : (" << x << ", " << y << ", " << z << ")" << std::endl;
  std::cout << "-- -- Center of mass of Heavy atoms: (" << com.x() << ", " << com.y() << ", " << com.z() << ")" << std::endl;

  //Translate the protein two angstroms in the x direction
  for(Polynucleotide_chain::Atoms_iterator it = P.atoms_begin(); it != P.atoms_end(); it++)
    P.get_x(*it) += 2;

  Polynucleotide_chain::Point_3 new_com = P.compute_heavy_atoms_center_of_mass();
  double distance = CGAL::sqrt(CGAL::squared_distance(com, new_com));
  std::cout << "-- -- Distance between new and old center of mass: " << distance << std::endl;

  //Compute internal coordinates using iterators over all of them :
  double mean_length = 0, num_bonds = 0;
  for(Polynucleotide_chain::Bond_iterator it = P.bonds_begin(); it != P.bonds_end(); it++)
    {
      mean_length += (*it).get_bond_length();
      num_bonds++;
    }
  std::cout << "-- -- Mean bond length: " << (mean_length/num_bonds) << std::endl;

  double mean_valence_angle = 0, num_angles = 0;
  for(Polynucleotide_chain::Bond_angle_iterator it = P.bond_angles_begin(); it != P.bond_angles_end(); it++)
    {
      mean_valence_angle +=  (*it).get_valence_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean valence angle: " << (mean_valence_angle/num_angles) << std::endl;

  double mean_dihedral_angle = 0;
  num_angles = 0;
  for(Polynucleotide_chain::Dihedral_angle_iterator it = P.dihedral_angles_begin(); it != P.dihedral_angles_end(); it++)
    {
      mean_dihedral_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean dihedral angle: " << (mean_dihedral_angle/num_angles) << std::endl;

  // Calculate stats by residue
  std::cout << std::endl << "-- Statistics using residue-based functions : " << std::endl;
  for(Polynucleotide_chain::Residues_iterator it = P.residues_begin(); it != P.residues_end(); it++)
    {
	  stats_nucleotide(P, *it);
    }

  //////////////////////////////////////////////////////////////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////

  // Calculate mean alpha angle by iterating over residues
  double mean_angle;
  mean_angle = 0; num_angles = 0;
  for(Polynucleotide_chain::Residues_iterator it = P.residues_begin(); it != P.residues_end(); it++)
    {
      Polynucleotide_chain::Residue& res = *it;
      unsigned resid = res.residue_sequence_number();
      mean_angle += resid != P.get_first_residue().residue_sequence_number() ? P.get_alpha_angle(res).second : 0;
      num_angles += resid != P.get_first_residue().residue_sequence_number() ? 1 : 0;
    }
  std::cout << "-- -- Mean alpha angle (iterating over residues): " << to_degrees((mean_angle/num_angles)) << std::endl;

  // Calculate mean alpha by using a Alpha_iterator (Psi_iterator, Omega_iterator):
  mean_angle = 0; num_angles = 0;
  for(Polynucleotide_chain::Alpha_iterator it = P.alpha_angles_begin(); it != P.alpha_angles_end(); it++)
    {
      mean_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean alpha angle (Alpha_iterator): should match preceding " << to_degrees((mean_angle/num_angles)) << std::endl;

  // Iterate over alphas by using a 'Chosen_angle_iterator' which is a Dihedral_angle_iterator filtered using P_alpha as chosen_angle
  Polynucleotide_chain::Is_Chosen_angle chosen_angle(SBL::CSB::NT_alpha);
  mean_angle = 0; num_angles = 0;
  for(Polynucleotide_chain::Chosen_angle_iterator it = P.chosen_angles_begin(chosen_angle); it != P.chosen_angles_end(chosen_angle); it++){
      mean_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean alpha angle (Chosen_angle_iterator): should match preceding " << to_degrees((mean_angle/num_angles)) << std::endl;

 }
 

int main(int argv, char** argc){

  // Try to use a Molecular_colvalent_structure_loader
  // nbut not now
  
  // Protein chains
  
  Protein_loader loader;
  parse_command_line(argv, argc, loader);
  bool b = loader.load(true, std::cout);
  if(!b)
    return -1;

  Protein_representation& prot = *(loader.get_protein_representations()[0]);

  for(Protein_representation::Polypeptide_chains_iterator
    it = prot.chains_begin(); it != prot.chains_end(); it++)
        {
            it->second.set_chain_type();
	        if (is_polypeptide(it->second))
                stats_polypeptide_chain(it->second);
		}
  
  // Nucleic acid chains

  Nucleic_acid_loader loader2;
  parse_command_line(argv, argc, loader2);
  b = loader2.load(true, std::cout);
  if(!b)
    return -1;

  Nucleic_acid_representation& na = *(loader2.get_nucleic_acid_representations()[0]);

  for(Nucleic_acid_representation::Polynucleotide_chains_iterator
    it = na.chains_begin(); it != na.chains_end(); it++)
        {
            it->second.set_chain_type();
	        if (not is_polypeptide(it->second))
                stats_polynucleotide_chain(it->second);
		}

  return 0;

}

