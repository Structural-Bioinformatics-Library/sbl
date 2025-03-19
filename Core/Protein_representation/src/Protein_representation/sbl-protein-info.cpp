//! \sbl_add_program_to_Applications{sbl-protein-info.exe, Loads a PDB file and prints a number of statistics about the loaded polypetidic chains, Protein_representation}

#include <iostream>
#include <sstream>
#include <iterator>
#include <algorithm>
#include <math.h>

#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>

// From Atom to Protein
#include <SBL/CSB/Protein_representation_instantiations.hpp>

typedef SBL::CSB::Protein_representation_HIT                                   Protein_representation;
typedef SBL::CSB::Protein_loader_HIT                                           Protein_loader;

typedef typename Protein_representation::Molecular_system                     Molecular_system;
typedef typename Protein_representation::Polypeptide_chain                     Polypeptide_chain;
typedef typename Protein_representation::Conformation_type                     Conformation;

typedef typename Molecular_system::Residue                                                Residue;
typedef typename Molecular_system::Secondary_structure_element                            SSE;
typedef typename Molecular_system::Model                                                  Molecular_model;

typedef typename Polypeptide_chain::Residue Residue;
typedef typename Polypeptide_chain::Particle_traits                            Particle_traits;
typedef typename Polypeptide_chain::Molecular_covalent_structure               Covalent_structure;

typedef typename Covalent_structure::Particles_iterator                                   Particles_iterator;

typedef typename Particle_traits::Particle_type                                           Atom;


void parse_command_line(int argc, char *argv[], Protein_loader& loader)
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

void stats_residue(Polypeptide_chain& chain, Residue& res){
  int i = 0;
  std::cerr << "Residue sequence number is "  << res.residue_sequence_number() << "\n";
  for (Polypeptide_chain::Residue_atoms_iterator it = chain.atoms_begin(res); it != chain.atoms_end(res); it++){
    auto at = *it;
    std::cerr << "Atom-in-residue: " << i++ << " " << at.atom_serial_number()  << " " << at.atom_name() << std::endl;
  }

  unsigned resid = res.residue_sequence_number();
  double phi = resid != chain.get_first_residue().residue_sequence_number() ? to_degrees(chain.get_phi_angle(res).second) : -1;
  double psi = resid != chain.get_last_residue().residue_sequence_number() ? to_degrees(chain.get_psi_angle(res).second) : -1;
  double omega = resid != chain.get_last_residue().residue_sequence_number() ? to_degrees(chain.get_omega_angle_Cter(res).second) : -1;
    
  std::cout << "phi psi omega:" << phi << " " << psi << " " << omega << "\n";
  Polypeptide_chain::Chi_iterator itb = chain.chi_angles_begin(res), ite = chain.chi_angles_end(res); 
  for(; itb != ite; itb++)
    std::cout << to_degrees( (*itb).get_dihedral_angle() ) << "\n";
  std::cout << "\n";
  std::cerr << "\n";
}

void stats_chain(Polypeptide_chain& P){

  std::cout << std::endl << "Statistics over chain " << P.get_chain_id() << std::endl;
  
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

  //Count the residues of each type
  std::cout << std::endl << "-- Number of residues of each type : " << std::endl;
  std::map<std::string, std::size_t> res_names;

  for(Polypeptide_chain::Residues_iterator it = P.residues_begin(); it != P.residues_end(); it++)
    {
      // example: angles of Arginine 368 of chain A in 3C7B; see PNAS paper Phisical checkup
      //if (it->residue_sequence_number() == 368)
	stats_residue(P, *it);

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

  //Compute internal coordinates :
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
  
  double mean_phi_angle = 0;
  num_angles = 0;
  for(Polypeptide_chain::Phi_iterator it = P.phi_angles_begin(); it != P.phi_angles_end(); it++)
    {
      // angle = (*it).get_dihedral_angle();
      // std::cout << angle << std::endl;
      // mean_phi_angle +=  angle;
      mean_phi_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean phi angle: " << (mean_phi_angle/num_angles) << std::endl;

  // Define predicate 'chosen_angle' for the desired dihedral angle
  // class Polypeptide_chain::Is_Chosen_angle chosen_angle = Polypeptide_chain::Is_Chosen_angle(SBL::CSB::P_phi);
  Polypeptide_chain::Is_Chosen_angle choose_phi(SBL::CSB::P_phi);
  mean_phi_angle = 0; num_angles = 0;
  for(Polypeptide_chain::Chosen_angle_iterator it = P.chosen_angles_begin(choose_phi); it != P.chosen_angles_end(choose_phi); it++){
      mean_phi_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Test: Should match mean phi angle: " << (mean_phi_angle/num_angles) << std::endl;
  
  double mean_psi_angle = 0;
  num_angles = 0;
  for(Polypeptide_chain::Psi_iterator it = P.psi_angles_begin(); it != P.psi_angles_end(); it++){
      mean_psi_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean psi angle: " << (mean_psi_angle/num_angles) << std::endl;

  Polypeptide_chain::Is_Chosen_angle choose_psi(SBL::CSB::P_psi);
  mean_psi_angle = 0; num_angles = 0;
  for(Polypeptide_chain::Chosen_angle_iterator it = P.chosen_angles_begin(choose_psi); it != P.chosen_angles_end(choose_psi); it++){
      mean_psi_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Test: Should match mean psi angle: " << (mean_psi_angle/num_angles) << std::endl;
  
  double mean_omega_angle = 0;
  num_angles = 0;
  for(Polypeptide_chain::Omega_iterator it = P.omega_angles_begin(); it != P.omega_angles_end(); it++)
    {
      //angle = (*it).get_dihedral_angle();
      //std::cout << angle << std::endl;
      //mean_omega_angle +=  angle;
      mean_omega_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean omega angle: " << (mean_omega_angle/num_angles) << std::endl;
  
  Polypeptide_chain::Is_Chosen_angle choose_omega(SBL::CSB::P_omega);
  mean_omega_angle = 0; num_angles = 0;
  for(Polypeptide_chain::Chosen_angle_iterator it = P.chosen_angles_begin(choose_omega); it != P.chosen_angles_end(choose_omega); it++){
      mean_omega_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Test: Should match mean omega angle: " << (mean_omega_angle/num_angles) << std::endl;
}
  
int main(int argv, char** argc){
  
  Protein_loader loader;
  parse_command_line(argv, argc, loader);
  bool b = loader.load(true, std::cout);
  
  if(!b)
    return -1;

  Protein_representation& prot = *(loader.get_protein_representations()[0]);

  for(Protein_representation::Polypeptide_chains_iterator
	it = prot.chains_begin(); it != prot.chains_end(); it++)
    stats_chain(it->second);

  return 0;

}

