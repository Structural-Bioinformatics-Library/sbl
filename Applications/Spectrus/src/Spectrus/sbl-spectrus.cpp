
#include <list>
#include <iostream>
#include <filesystem>
#include <sstream>
#include <fstream>
#include <iterator>
#include <algorithm>

#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
#include <SBL/CSB/Particle_info_for_proteins.hpp>
#include <SBL/CSB/Polypeptide_chain_representation.hpp>
#include <SBL/CSB/Protein_representation.hpp>

#include <SBL/IO/Protein_representation_loader.h>

//#include<SBL/CSB/Multiple_sequence_alignment_polypeptide_representation.hpp>

#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
#include <SBL/CSB/Conformation_traits_vector.hpp>

#include <SBL/IO/Protein_representation_loader.h>
#include <SBL/CSB/Multiple_sequence_alignment_DS.hpp>

#include "Spectrus.hpp"

// Existing
//i===============================================================================

typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>                               Particle_traits;
typedef typename Particle_traits::Molecular_system                                        Molecular_system;
typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>                           Particle_info;
typedef SBL::CSB::T_Particle_info_traits<Particle_info>                                   Particle_info_traits;

typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                           Covalent_structure;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure> Covalent_structure_builder;

typedef std::vector<double>                                                               Conformation;

typedef SBL::CSB::T_Polypeptide_chain_representation <Particle_traits, Covalent_structure, Conformation>   Polypeptide_chain_representation;

typedef SBL::CSB::T_Protein_representation<Polypeptide_chain_representation> Protein_representation;

typedef SBL::IO::T_Protein_representation_loader<Protein_representation> Loader;


typedef SBL::CSB::T_Multiple_sequence_alignment_DS<std::string, SBL::CSB::Residue_one_letter_code, float> MSA_one_letter_code;

class Spectrus_traits_class_sbl{
  public:
  typedef Polypeptide_chain_representation AA_Polypeptide_chain_representation;
  typedef MSA_one_letter_code Multiple_sequence_alignment;

};
typedef T_Spectrus<Spectrus_traits_class_sbl> Spectrus;


void parse_command_line(int argc, char *argv[],boost::program_options::variables_map& vm,Spectrus_mode& spectrus_mode)
{
  boost::program_options::options_description description("Options");

  bool help = false;
  
  description.add_options()
    ("msa_file,m", boost::program_options::value<std::string>(), "Multiple sequence alignment in a fasta file")
    ("pdb_file,f", boost::program_options::value<std::string>(), "path to a single pdb file")
    ("chain,c", boost::program_options::value<std::string>(), "chain to select in pdb_file")
    ("pdb_path_file,p", boost::program_options::value<std::string>(), "File containing on each line the path of a pdb file (required if mode = MSA)")
    ("pdb_path_file_prefix", boost::program_options::value<std::string>(), "path to prefix the paths in pdb_path_file")
    ("mode,s", boost::program_options::value<std::string>(), "Mode: MSA, DM, ENM")
    ("result_dir,r", boost::program_options::value<std::string>(), "Directory to put the output")
    ("threshold,t", boost::program_options::value<double>()->default_value(10.), "Distance threshold")
    ("ncov_max_dist", boost::program_options::value<double>()->default_value(7.5), "Distance threshold used by the contact finder to define non covalent bond")
    ("covalent_stiffness,cs", boost::program_options::value<double>()->default_value(10.), "Stiffness of covalent bonds")
    ("non_covalent_stiffness,ncs", boost::program_options::value<double>()->default_value(1.), "Stiffness of non covalent bonds")
    ("h_bond_stiffness,ncs", boost::program_options::value<double>()->default_value(5.), "Stiffness of hydrogen bonds (only used if --dssp_file is set)")
    ("dssp_file,d", boost::program_options::value<std::string>(), "path to a dssp file")
    ("use_Jacobi_SVD,J", boost::program_options::bool_switch()->implicit_value(true)->default_value(false), "use Jacobi EigenSolver instead of BDCSVD")
    ("verbose,v", boost::program_options::bool_switch()->implicit_value(true)->default_value(false), "print log messages")
    ("help,h", boost::program_options::bool_switch(&help)->implicit_value(true)->default_value(false), "Print this help message");

  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);

  if (vm.count("mode")){
    const std::map<std::string,Spectrus_mode> mode_string_to_mode = {
      {"MSA", Spectrus_mode::Spectrus_MSA},
      {"DM",Spectrus_mode::Spectrus_DM,},
      {"ENM",Spectrus_mode::Spectrus_ENM}
    };
    try{
      spectrus_mode = mode_string_to_mode.at(vm["mode"].as<std::string>());
    }
    catch(const std::out_of_range& e){
      std::cerr << "Unkown mode" << std::endl;
      help = true;
    }
  }
  if (vm.count("msa_file")==0 && spectrus_mode == Spectrus_mode::Spectrus_MSA){
    std::cerr << "Please provide a msa file with --msa_file" << std::endl;
    help = true;
  }
  if (vm.count("pdb_path_file")==0 && spectrus_mode == Spectrus_mode::Spectrus_MSA){
    std::cerr << "Please provide a pdb path file with --pdb_path_file" << std::endl;
    help = true;
  }
  if (vm.count("pdb_path_file")==0 && vm.count("pdb_path_file_prefix")==1 ){
    std::cerr << "pdb_path_file_prefix is only useful if a pdb_path_file is given" << std::endl;
    help = true;
  }
  if (vm.count("msa_file")==1 && spectrus_mode != Spectrus_mode::Spectrus_MSA){
    std::cerr << "--msa_file was provided but the mode provided does not require a msa file\n"
      << "msa file will not be used" << std::endl;
  }
  if (vm.count("dssp_file")==1 && spectrus_mode == Spectrus_mode::Spectrus_MSA){
    std::cerr << "--dssp_file was provided but the mode provided does not require a dssp file\n"
      << "dssp file will not be used" << std::endl;
  }
  if (vm.count("pdb_file")==0 && vm.count("pdb_path_file")==0){
    std::cerr << "Please provide a pdb file with --pdb_file" << std::endl;
    help = true;
  }
  if (vm.count("pdb_file")==1 && vm.count("pdb_path_file")==1){
    std::cerr << "Please provide a pdb file with --pdb_file" << std::endl;
    help = true;
  }
  if (vm.count("pdb_file")==1 && vm.count("chain")!=1){
    std::cerr << "Please provide a chain to select in pdb_file with --chain" << std::endl;
    help = true;
  }
  if (vm.count("pdb_file")!=1 && vm.count("chain")==1){
    std::cerr << "When using --pdb_path_file, the chains selected must be specified in the pdb path file" << std::endl;
    help = true;
  }

  if(argc == 1 || help)
    {
      std::cout << description << std::endl;
      exit(EXIT_FAILURE);
    }
}

// never used anymore
// bool load_pdb_directory(std::string& pdb_directory, std::vector<std::string>& pdb_file_path_vec)
// {
//   std::filesystem::path pdb_dir_path(pdb_directory);
//   std::filesystem::directory_entry pdb_dir_entry(pdb_dir_path);
//   if (!pdb_dir_entry.exists() || !pdb_dir_entry.is_directory()){
//     std::cerr << "Pdb directory is invalid" << std::endl;
//     return false;
//   }
//   unsigned file_count = 0;
//   for (std::filesystem::directory_entry pdb_entry : std::filesystem::directory_iterator(pdb_dir_path)){
//     if (pdb_entry.is_regular_file() && pdb_entry.path().extension() == ".pdb"){
//       std::cout << "addind " << std::filesystem::canonical(pdb_entry.path()) << std::endl;
//       pdb_file_path_vec.push_back(std::filesystem::canonical(pdb_entry.path()).string());
//       ++file_count;
//     }
//   }

//   if (file_count == 0){
//     std::cerr << "pdb directory is empty" << std::endl;
//     return false;
//   }

//   return true;
// }

bool load_pdb_path_file(
  std::string& pdb_path_file, 
  std::vector<std::pair<std::string,std::string>>& pdb_file_path_vec,
  std::string& pdb_path_file_prefix)
{
  std::ifstream ifs(pdb_path_file);
  unsigned file_count = 0;
  for (std::string line ; std::getline(ifs,line);){
    if (line[0] != '#'){

      unsigned sep = line.find(" ");
      std::string path = line.substr(0,sep);
      std::string chain = line.substr(sep+1);

      std::filesystem::path pdb_path(pdb_path_file_prefix);
      pdb_path /= std::filesystem::path(path);
      std::filesystem::directory_entry pdb_file_entry(pdb_path);
      if (!pdb_file_entry.exists() || !pdb_file_entry.is_regular_file()){
        std::cerr << "Pdb file "<<line<<" is invalid" << std::endl;
        return false;
      }
      if (chain.length() != 1){
        std::cerr << "One chain id must be provided : " << line << std::endl;
        return false;
      }

      pdb_file_path_vec.push_back(std::make_pair(std::filesystem::canonical(pdb_path).string(),chain));
      ++file_count;
    }
  }
  if (file_count == 0){
    std::cerr << "pdb path file is empty" << std::endl;
    return false;
  }
  return true;
}

void stats_chain(Polypeptide_chain_representation& P){

  std::cout << std::endl << "Statistics over chain " << P.get_chain_id() << std::endl;
  
  std::cout << "Found " << P.get_number_of_components() << " components in the chain" << std::endl;
      
  //Count the number of elements of each type :
  //Compute min / max / average of temperature factors :
  double min_B = 0, max_B = 0, ave_B = 0;
  std::cout << std::endl << "-- Number of elements of each type : " << std::endl;
  std::map<std::string, std::size_t> elements;
  for(Polypeptide_chain_representation::Atoms_iterator it = P.atoms_begin(); it != P.atoms_end(); it++)
    {
      //if((*it).is_hetatm())
      //std::cout << ESBTL::PDB::get_atom_pdb_format(*it) << std::endl;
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
  std::cout << "-- -- Found in the backbone between residues " << P.get_first_residue().residue_sequence_number() << P.get_first_residue().insertion_code() << " and " <<  P.get_last_residue().residue_sequence_number() << P.get_last_residue().insertion_code()<<  ": " << cas.size() << " CA, " << cs.size() << " C, " << ns.size() << " N." << std::endl;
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
	std::cout << "-- -- Found in the component between residues " << P.get_first_residue(i).residue_sequence_number() << P.get_first_residue(i).insertion_code() << " and " <<  P.get_last_residue(i).residue_sequence_number() << P.get_last_residue(i).insertion_code()<<  ": " << cas.size() << " CA, " << cs.size() << " C, " << ns.size() << " N." << std::endl;
      }

  //Count the residues of each type
  std::cout << std::endl << "-- Number of residues of each type : " << std::endl;
  std::map<std::string, std::size_t> res_names;

  for(Polypeptide_chain_representation::Residues_iterator it = P.residues_begin(); it != P.residues_end(); it++)
    {
      std::string res_name = it->residue_name();
      std::map<std::string, std::size_t>::iterator find = res_names.find(res_name);
      if(find == res_names.end())
        find = res_names.insert(std::make_pair(res_name, 0)).first;
      find->second++;	
    }

  for(std::map<std::string, std::size_t>::const_iterator it = res_names.begin(); it != res_names.end(); it++)
    std::cout << "-- -- " << it->first << " : " << it->second << std::endl;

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

  double mean_dihedral_angle = 0;
  num_angles = 0;
  for(Polypeptide_chain_representation::Dihedral_angle_iterator it = P.dihedral_angles_begin(); it != P.dihedral_angles_end(); it++)
    {
      mean_dihedral_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean dihedral angle: " << (mean_dihedral_angle/num_angles) << std::endl;
  
  double mean_phi_angle = 0;
  num_angles = 0;
  for(Polypeptide_chain_representation::Phi_iterator it = P.phi_angles_begin(); it != P.phi_angles_end(); it++)
    {
      mean_phi_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean phi angle: " << (mean_phi_angle/num_angles) << std::endl;

  double mean_psi_angle = 0;
  num_angles = 0;
  for(Polypeptide_chain_representation::Psi_iterator it = P.psi_angles_begin(); it != P.psi_angles_end(); it++)
    {
      mean_psi_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }
  std::cout << "-- -- Mean psi angle: " << (mean_psi_angle/num_angles) << std::endl;

  double mean_omega_angle = 0;
  num_angles = 0;
  for(Polypeptide_chain_representation::Omega_iterator it = P.omega_angles_begin(); it != P.omega_angles_end(); it++)
    {
      mean_omega_angle +=  (*it).get_dihedral_angle();
      num_angles++;
    }

  std::cout << "-- -- Mean omega angle: " << (mean_omega_angle/num_angles) << std::endl;

}


int main(int argv, char** argc){

  boost::program_options::variables_map vm;
  Spectrus_mode spectrus_mode = Spectrus_mode::Spectrus_MSA;
  parse_command_line(argv, argc, vm, spectrus_mode);

  std::vector<std::pair<std::string,std::string>> pdb_file_path_vec;

  if (vm.count("pdb_path_file")){
    std::string pdb_path_file = vm["pdb_path_file"].as<std::string>();
    std::string pdb_path_file_prefix;
    if (vm.count("pdb_path_file_prefix")){
      pdb_path_file_prefix = vm["pdb_path_file_prefix"].as<std::string>();
    }
    else{
      pdb_path_file_prefix = "";
    }
  load_pdb_path_file(pdb_path_file,pdb_file_path_vec, pdb_path_file_prefix);
  }
  else {
    pdb_file_path_vec.push_back(
      std::make_pair(
        vm["pdb_file"].as<std::string>(),
        vm["chain"].as<std::string>()));
  }


  std::filesystem::path result_dir_path;
  if (vm.count("result_dir")){
    result_dir_path = std::filesystem::path(vm["result_dir"].as<std::string>());
  }
  else {
    result_dir_path = std::filesystem::path("./results");
  }

  if (!std::filesystem::directory_entry(result_dir_path).is_directory()){
    if (!std::filesystem::create_directories(result_dir_path)){
      std::cerr << "error creating directory " << result_dir_path << std::endl;
      return -1;
    }
  }
  std::string result_dir = std::filesystem::canonical(result_dir_path).string();

  Loader loader;
  std::cout << "Pdb files found : \n";
  unsigned i = 0;
  for (auto& path_chain_pair : pdb_file_path_vec ){
    std::cout << path_chain_pair.first << "\n";
    loader.get_molecular_covalent_structure_loader().set_loaded_file_paths( {path_chain_pair.first} );
    loader.get_molecular_covalent_structure_loader().set_loaded_chains( {{path_chain_pair.second}} );
    i++;
  }
  std::cout << std::endl;

  loader.get_molecular_covalent_structure_loader().set_loaded_hetatms(false);
  loader.get_molecular_covalent_structure_loader().set_loaded_water(false);
  loader.get_molecular_covalent_structure_loader().set_allow_incomplete_chains(true);
  // loader.get_molecular_covalent_structure_loader().set_occupancy_factor(1); //xfc : check here
  
  bool b = loader.load(vm["verbose"].as<bool>(), std::cout);
  if(!b) {
    std::cout << "error while loading pdb files" << std::endl;
    return -1;
  }

  std::vector<Polypeptide_chain_representation*> chains;
  // for (unsigned i = 0; i< loader.get_number_of_loaded_proteins(); i++){
  //   chains.push_back(&(loader.get_protein(i).chains_begin()->second));
  // }
  for(auto& protein : loader.get_protein_representations()){
    chains.push_back( &(protein->chains_begin()->second) );
  }

  // todo xfc: remove duplicated code
  if (spectrus_mode == Spectrus_mode::Spectrus_MSA){
    std::string msa_file_path = vm["msa_file"].as<std::string>();
    MSA_one_letter_code msa;
    if (!msa.load(msa_file_path)){
      return -1;
    }
    std::cout << "MSA\n";
    msa.print();
    std::cout << "\nalignment_index_to_chain_index\n";
    msa.print_alignment_index_to_chain_index();
    msa.setup_valid_alignment(0);
    std::cout << "\nvalid_alignment_index_to_chain_index\n";
    msa.print_valid_alignment_index_to_chain_index();

    Spectrus spectrus (chains,&msa,result_dir);

    spectrus.set_similarity_distance_threshold(vm["threshold"].as<double>());
    spectrus.set_max_k(19);
    spectrus.set_verbose(vm["verbose"].as<bool>());

    spectrus.doit_all();
  }
  else{
    if (vm["verbose"].as<bool>())
      stats_chain(*chains[0]);
    Spectrus spectrus (chains,spectrus_mode,result_dir);

    spectrus.set_similarity_distance_threshold(vm["threshold"].as<double>());
    spectrus.set_contact_map_dist_threshold (vm["ncov_max_dist"].as<double>());
    spectrus.set_max_k(19);
    spectrus.set_verbose(vm["verbose"].as<bool>());

    spectrus.set_non_covalent_stiffness(vm["non_covalent_stiffness"].as<double>());
    spectrus.set_covalent_stiffness(vm["covalent_stiffness"].as<double>());
    spectrus.set_h_bond_stiffness(vm["h_bond_stiffness"].as<double>());

    spectrus.set_use_BDCSVD(not vm["use_Jacobi_SVD"].as<bool>());

    if(vm.count("dssp_file")){
      spectrus.set_use_dssp(true);
      spectrus.set_dssp_fname(vm["dssp_file"].as<std::string>());
      spectrus.set_chain_id(vm["chain"].as<std::string>()[0]);
    }

    spectrus.doit_all();
  }
}
