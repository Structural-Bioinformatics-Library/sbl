//! \sbl_add_program_to_Applications{sbl-protein-info.exe, Loads a PDB file and prints a number of statistics about the loaded polypetidic chains, Nucleic_acid_representation}

#include <iostream>
#include <sstream>
#include <iterator>
#include <algorithm>
#include <math.h>

#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>

// From Atom to Protein
#include <SBL/CSB/Nucleic_acid_representation_instantiations.hpp>

typedef SBL::CSB::Nucleic_acid_representation_HIT                              Nucleic_acid_representation;
typedef SBL::CSB::Nucleic_acid_loader_HIT                                      Nucleic_acid_loader;

typedef typename Nucleic_acid_representation::Molecular_system                 Molecular_system;
typedef typename Nucleic_acid_representation::Polynucleotide_chain             Polynucleotide_chain;
typedef typename Nucleic_acid_representation::Conformation_type                Conformation;

typedef typename Molecular_system::Residue                                     Residue;
typedef typename Molecular_system::Secondary_structure_element                 SSE;
typedef typename Molecular_system::Model                                       Molecular_model;

typedef typename Polynucleotide_chain::Residue Residue;
typedef typename Polynucleotide_chain::Particle_traits                         Particle_traits;
typedef typename Polynucleotide_chain::Molecular_covalent_structure            Covalent_structure;

typedef typename Covalent_structure::Particles_iterator                        Particles_iterator;

typedef typename Particle_traits::Particle_type                                Atom;


void parse_command_line(int argc, char *argv[], Nucleic_acid_loader& loader)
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


void stats_residue(Polynucleotide_chain& P, Residue& res){

  int i = 0;
  std::cout << "Residue " << res.residue_name() << " chain " << P.get_chain_id() << " sequence number is "  << res.residue_sequence_number() << "\n";
  for (Polynucleotide_chain::Residue_atoms_iterator it = P.atoms_begin(res); it != P.atoms_end(res); it++){
    auto at = *it;
    std::cout << "Atom-in-residue: " << i++ << " " << at.atom_serial_number()  << " " << at.atom_name() << std::endl;
  }

  // backbone

  // Calculate individual backbone dihedral angles using specifically coded functions
  double angle;
  angle = P.get_alpha_angle(res).first ? to_degrees(P.get_alpha_angle(res).second) : -999;
  std::cout << " angle alpha:" << angle << "\n";
  angle = P.get_beta_angle(res).first ? to_degrees(P.get_beta_angle(res).second) : -999;
  std::cout << "  angle beta:" << angle << "\n";

  // Calculate by iterating over backbone dihedral angle names with backbone dihedral angle offset map
  std::cout << "==> Iterate over backbone dihedral-angle names to get dihedral angles" << std::endl;
  std::string angle_name;
  int offset;
  for( auto angle_name: P.da_backbone_names){
    offset = P.da_backbone_offset_map.at(angle_name);
    angle = P.get_backbone_torsion_angle(offset, res).first ? to_degrees(P.get_backbone_torsion_angle(offset, res).second) : -999;
    std::cout << angle_name << " (offset " << offset << ") : " << angle << std::endl;
  }

  // sidechain
  
  // Calculate using the standard Chi_iterator using nucleotide-appropriate names (Nu_0, Nu_1, ...)
  std::cout << "==> Iterate over side-chain dihedral angles" << std::endl;
  Polynucleotide_chain::Chi_iterator itb = P.chi_angles_begin(res), ite = P.chi_angles_end(res);
  int j = 0;
  for(; itb != ite; itb++){
    angle_name = P.da_sidechain_names[j++];
    std::cout << angle_name << " : " << to_degrees( (*itb).get_dihedral_angle() ) << "\n";
  }
  std::cout << "\n";
}

void stats_by_residue(Polynucleotide_chain& P){

  std::cout << std::endl << "-- Statistics using residue-based functions : " << std::endl;
  //double phi = 0;
  for(Polynucleotide_chain::Residues_iterator it = P.residues_begin(); it != P.residues_end(); it++)
    {
      // example: angles of Arginine 368 of chain A in 3C7B; see PNAS paper Phisical checkup
      //if (it->residue_sequence_number() == 368)
	  stats_residue(P, *it);
    }
}

void stats_chain(Polynucleotide_chain& P){

  std::cout << std::endl << "Statistics over chain " << P.get_chain_id() << std::endl;
  
  P.set_chain_type();
  std::cout << "Chain type is " << P.get_chain_type() << std::endl;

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

  //Collect different atoms from the backbone of each residue
  std::vector<Polynucleotide_chain::Atom> ps, c4ps;
  Polynucleotide_chain::Backbone_iterator 
    itb = P.backbone_begin(), 
    ite = P.backbone_end();
  for(; itb != ite; itb++)
    {
      // std::cerr << "debugging " << P.get_chain_id() << " " << (*itb).residue_sequence_number() << " " << (*itb).atom_name() << "\n";
      std::string atom_name = (*itb).atom_name();
      if(atom_name.compare("P") == 0)    ps.push_back(*itb);
      else if(atom_name.compare("C4'") == 0) c4ps.push_back(*itb);
    }
  std::cout << "-- -- Found in the backbone between resids " 
	    << P.get_first_residue().residue_sequence_number() << P.get_first_residue().insertion_code() << " and " 
	    <<  P.get_last_residue().residue_sequence_number() << P.get_last_residue().insertion_code()<<  ": " 
	    << " P:" << ps.size()  << " C4':" << c4ps.size()  << std::endl;

  if(P.get_number_of_components() > 1)
    for(std::size_t i = 0; i < P.get_number_of_components(); i++)
      {
	ps.clear();
	c4ps.clear();
	for(Polynucleotide_chain::Backbone_iterator it = P.backbone_begin(i); it != P.backbone_end(i); it++)
	  {
	    std::string atom_name = (*it).atom_name();
	    if(atom_name.compare("P") == 0)    ps.push_back(*it);
	    else if(atom_name.compare("C4'") == 0) c4ps.push_back(*it);
	  }
	std::cout << "-- -- Found in the component between resids " << P.get_first_residue(i).residue_sequence_number() << P.get_first_residue(i).insertion_code() << " and " <<  P.get_last_residue(i).residue_sequence_number() << P.get_last_residue(i).insertion_code()<<  ": " << ps.size() << " P, " << c4ps.size() << " C4'." << std::endl;
      }

  //Compute the center of mass of the C4'
  std::cout << std::endl << "-- Geometric statistics :" << std::endl;
  double x = 0, y = 0, z = 0, num_c4ps = 0;
  for(Polynucleotide_chain::C4p_iterator it = P.c4ps_begin(); it != P.c4ps_end(); it++)
    {
      x += P.get_x(*it); y += P.get_y(*it); z += P.get_z(*it);
      num_c4ps++;
    }
  x /= num_c4ps; y /= num_c4ps; z /= num_c4ps;
  Polynucleotide_chain::Point_3 com = P.compute_heavy_atoms_center_of_mass();
  std::cout << "-- -- Center of mass of C4' atoms: (" << x << ", " << y << ", " << z << ")" << std::endl;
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
  stats_by_residue(P);
  
  // Calculate mean alpha angle by iterating over residues
  double mean_angle;
  mean_angle = 0; num_angles = 0;
  for(Polynucleotide_chain::Residues_iterator it = P.residues_begin(); it != P.residues_end(); it++)
    {
	  Residue& res = *it;
      unsigned resid = res.residue_sequence_number();
      mean_angle += resid != P.get_first_residue().residue_sequence_number() ? P.get_alpha_angle(res).second : 0;
      num_angles += resid != P.get_first_residue().residue_sequence_number() ? 1 : 0;
    }
  std::cout << "-- -- Mean alpha angle (using dedicated backbone dihedral angle function): " << to_degrees((mean_angle/num_angles)) << std::endl;

  // Iterate over alphas by using a Chosen_angle_iterator which is a Dihedral_angle_iterator filtered using NT_alpha as chosen_angle
  Polynucleotide_chain::Is_Chosen_angle chosen_angle(SBL::CSB::NT_alpha);
  mean_angle = 0; num_angles = 0;
  for(Polynucleotide_chain::Chosen_angle_iterator it = P.chosen_angles_begin(chosen_angle); it != P.chosen_angles_end(chosen_angle); it++){
      mean_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean alpha angle (using Chosen_angle_iterator): should match preceding " << to_degrees((mean_angle/num_angles)) << std::endl;
  
  // Iterate over beta dihedrals using a different Chosen_angle_iterator
  chosen_angle = Polynucleotide_chain::Is_Chosen_angle(SBL::CSB::NT_beta);
  mean_angle = 0; num_angles = 0;
  for(Polynucleotide_chain::Chosen_angle_iterator it = P.chosen_angles_begin(chosen_angle); it != P.chosen_angles_end(chosen_angle); it++){
      mean_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean beta angle (using Chosen_angle_iterator): " << to_degrees((mean_angle/num_angles)) << std::endl;

  // Iterate over gamma dihedrals using a different Chosen_angle_iterator
  chosen_angle = Polynucleotide_chain::Is_Chosen_angle(SBL::CSB::NT_gamma);
  mean_angle = 0; num_angles = 0;
  for(Polynucleotide_chain::Chosen_angle_iterator it = P.chosen_angles_begin(chosen_angle); it != P.chosen_angles_end(chosen_angle); it++){
      mean_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean gamma angle (using Chosen_angle_iterator): " << to_degrees((mean_angle/num_angles)) << std::endl;

  // Iterate over gamma dihedrals using a different Chosen_angle_iterator
  chosen_angle = Polynucleotide_chain::Is_Chosen_angle(SBL::CSB::NT_delta);
  mean_angle = 0; num_angles = 0;
  for(Polynucleotide_chain::Chosen_angle_iterator it = P.chosen_angles_begin(chosen_angle); it != P.chosen_angles_end(chosen_angle); it++){
      mean_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean delta angle (using Chosen_angle_iterator): " << to_degrees((mean_angle/num_angles)) << std::endl;

  // Iterate over gamma dihedrals using a different Chosen_angle_iterator
  chosen_angle = Polynucleotide_chain::Is_Chosen_angle(SBL::CSB::NT_epsilon);
  mean_angle = 0; num_angles = 0;
  for(Polynucleotide_chain::Chosen_angle_iterator it = P.chosen_angles_begin(chosen_angle); it != P.chosen_angles_end(chosen_angle); it++){
      mean_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean epsilon angle (using Chosen_angle_iterator): " << to_degrees((mean_angle/num_angles)) << std::endl;

  // Iterate over gamma dihedrals using a different Chosen_angle_iterator
  chosen_angle = Polynucleotide_chain::Is_Chosen_angle(SBL::CSB::NT_zeta);
  mean_angle = 0; num_angles = 0;
  for(Polynucleotide_chain::Chosen_angle_iterator it = P.chosen_angles_begin(chosen_angle); it != P.chosen_angles_end(chosen_angle); it++){
      mean_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean zeta angle (using Chosen_angle_iterator): " << to_degrees((mean_angle/num_angles)) << std::endl;

  // Iterate over another defined dihedral using a Chosen_angle_iterator
  chosen_angle = Polynucleotide_chain::Is_Chosen_angle(SBL::CSB::NT_pyr);
  mean_angle = 0; num_angles = 0;
  double angle;
  for(Polynucleotide_chain::Chosen_angle_iterator it = P.chosen_angles_begin(chosen_angle); it != P.chosen_angles_end(chosen_angle); it++){
      angle = (*it).get_dihedral_angle();
      std::cout << "  " << to_degrees(angle) << std::endl;
      mean_angle +=  angle;
      num_angles++;
    }
  std::cout << "-- -- Mean base chi angle (using Chosen_angle_iterator): " << to_degrees((mean_angle/num_angles)) << std::endl;
}  

int main(int argv, char** argc){
  
  Nucleic_acid_loader loader;
  parse_command_line(argv, argc, loader);
  bool b = loader.load(true, std::cout);
  
  if(!b)
    return -1;

  Nucleic_acid_representation& na = *(loader.get_nucleic_acid_representations()[0]);

  for(Nucleic_acid_representation::Polynucleotide_chains_iterator
	it = na.chains_begin(); it != na.chains_end(); it++)
    stats_chain(it->second);

  return 0;

}

