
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


void parse_command_line(int argc, char *argv[],boost::program_options::variables_map& vm,  Loader& loader)
{
  boost::program_options::options_description description("General Options");

  bool help = false;

  description.add_options()
    ("msa_file,m", boost::program_options::value<std::string>(), "Multiple sequence alignment in a fasta file")
    ("pdb_path_file", boost::program_options::value<std::string>(), "File containing paths to pdb files")
    ("pdb_path_file_prefix", boost::program_options::value<std::string>(), "path to prefix the paths in pdb_path_file")
    ("mode", boost::program_options::value<std::string>()->default_value("ENM"), "Mode: MSA, DM, ENM")
	("stiffness-mode", boost::program_options::value<std::string>()->default_value("max"), "Stiffness mode: sum, max")

    ("result_dir,r", boost::program_options::value<std::string>(), "Directory to put the output")

    ("sim_threshold,t", boost::program_options::value<double>()->default_value(10.), "Distance threshold for similarities")
    ("ncov_max_dist", boost::program_options::value<double>()->default_value(7.5), "Distance threshold for non covalent contacts")

    ("covalent_stiffness,cs", boost::program_options::value<double>()->default_value(10.), "Stiffness of covalent bonds")
    ("non_covalent_stiffness,ncs", boost::program_options::value<double>()->default_value(1.), "Stiffness of non covalent bonds")
    ("h_bond_stiffness,ncs", boost::program_options::value<double>()->default_value(5.), "Stiffness of hydrogen bonds (only used if --dssp_file is set)")

    ("dssp_file,d", boost::program_options::value<std::string>(), "path to a dssp file")
    ("use_Jacobi_SVD,J", boost::program_options::bool_switch()->implicit_value(true)->default_value(false), "use Jacobi EigenSolver instead of BDCSVD")
    ("verbose,v", boost::program_options::bool_switch()->implicit_value(true)->default_value(false), "print log messages")
    ("help,h", boost::program_options::bool_switch(&help)->implicit_value(true)->default_value(false), "Print this help message");

  description.add( loader.add_options() );

  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);

  if(argc == 1 || help) {
    std::cout << description << std::endl;
    exit(EXIT_FAILURE);
  }
}


bool load_pdb_path_file(std::string& pdb_path_file, std::vector<std::pair<std::string, std::string>>& pdb_file_path_vec, std::string& pdb_path_file_prefix) {
  std::ifstream ifs(pdb_path_file);

  unsigned file_count = 0;
  for (std::string line ; std::getline(ifs,line);) {
    if (line[0] != '#') {
      unsigned sep = line.find(" ");
      std::string path = line.substr(0,sep);
      std::string chain = line.substr(sep+1);

      std::filesystem::path pdb_path(pdb_path_file_prefix);
      pdb_path /= std::filesystem::path(path);
      std::filesystem::directory_entry pdb_file_entry(pdb_path);

      if (!pdb_file_entry.exists() || !pdb_file_entry.is_regular_file()){
        std::cerr << "Pdb file "<< line <<" is invalid" << std::endl;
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



int main(int argv, char** argc) {
  Loader loader;
  Loader::Molecular_covalent_structure_loader& mcsl = loader.get_molecular_covalent_structure_loader();

  bool help  = false;
  boost::program_options::variables_map vm;

  // add spectrus options and parse command line
  parse_command_line(argv, argc, vm, loader);

  // we now unfold the vm map and prepare the pieces of information needed by spectrus
  // usefull checks
  if (vm.count("pdb_path_file")==0 && vm.count("pdb_path_file_prefix")==1 ) {
	std::cerr << "pdb_path_file_prefix is only useful if a pdb_path_file is given" << std::endl;
	help = true;
  }

  // Spectrus mode
  Spectrus_mode spectrus_mode = Spectrus_mode::Spectrus_MSA;
  if (vm.count("mode")){
	  std::string mode_str =   vm["mode"].as<std::string>();
	  if (mode_str == "MSA") spectrus_mode = Spectrus_mode::Spectrus_MSA;
	  else if (mode_str == "DM")  spectrus_mode = Spectrus_mode::Spectrus_DM;
	  else if (mode_str == "ENM") spectrus_mode = Spectrus_mode::Spectrus_ENM;
	  else {std::cerr << "Spectrus mode unknown.  exiting.\n"; exit(0); }
  }

  // stiffness mode: max or sum
  ENM_stiffness_mode stiffness_mode = ENM_stiffness_mode::ENM_weights_max;
  if (vm.count("stiffness-mode")){
	std::string smode_str =   vm["stiffness-mode"].as<std::string>();
	if (smode_str == "max") stiffness_mode = ENM_stiffness_mode::ENM_weights_max;
	else if (smode_str == "sum") stiffness_mode = ENM_stiffness_mode::ENM_weights_sum;
	else {std::cerr << "ENM stiffness mode unknown.  exiting.\n"; exit(0); }
  }

  // pdb_path_file has priority over pdb_file
  std::vector<std::pair<std::string,std::string>> pdb_file_path_vec;
  if (vm.count("pdb_path_file")) {
	std::string pdb_path_file = vm["pdb_path_file"].as<std::string>();
	std::string pdb_path_file_prefix;
	if (vm.count("pdb_path_file_prefix")){
	  pdb_path_file_prefix = vm["pdb_path_file_prefix"].as<std::string>();
	} else 		pdb_path_file_prefix = "";
	load_pdb_path_file(pdb_path_file,pdb_file_path_vec, pdb_path_file_prefix);
  }
  else {
	auto& files = mcsl.get_loaded_file_paths();
	auto& chains = mcsl.get_loaded_chains();
	std::size_t nb_files = files.size();
	if (nb_files == 0) { std::cerr << "Either pdb_path_file and pdb_path_file_prefix, or loaded_filepath must be set" << std::endl; return -1; }

	std::size_t nb_chains = chains.size();
	if(nb_files != nb_chains) { std::cerr << "As many chains as files must be provided" << std::endl; return -1; }

	for(std::size_t i = 0; i < nb_files; ++i) {
	  if(chains[i].size() == 0) { std::cerr << "Chains must be set." << std::endl; return -1; }
	  pdb_file_path_vec.push_back( std::make_pair( files[i], chains[i][0]));
	}
  }//end else

  // result_dir_path
  std::filesystem::path result_dir_path;
  if (vm.count("result_dir"))    result_dir_path = std::filesystem::path(vm["result_dir"].as<std::string>());
  else     result_dir_path = std::filesystem::path("./results");

  if (!std::filesystem::directory_entry(result_dir_path).is_directory()){
    if (!std::filesystem::create_directories(result_dir_path)){
      std::cerr << "error creating directory " << result_dir_path << std::endl;
      return -1;
    }
  }
  std::string result_dir = std::filesystem::canonical(result_dir_path).string();


  std::cout << "Pdb files found : \n";
  unsigned i = 0;
  for (auto& path_chain_pair : pdb_file_path_vec ){
    std::cout << path_chain_pair.first << "\n";
    mcsl.set_loaded_file_paths( {path_chain_pair.first} );
    mcsl.set_loaded_chains( {{path_chain_pair.second}} );
    i++;
  }
  std::cout << std::endl;

  mcsl.set_loaded_hetatms(false);
  mcsl.set_loaded_water(false);
  mcsl.set_allow_incomplete_chains(true);
  // mcsl.set_occupancy_factor(1); //xfc : check here

  bool b = loader.load(vm["verbose"].as<bool>(), std::cout);
  if (!b) {
    std::cout << "error while loading pdb files" << std::endl;
    return -1;
  }

  std::vector<Polypeptide_chain_representation*> chains;
  for(auto& protein : loader.get_protein_representations()) {
    chains.push_back( &(protein->chains_begin()->second) );
  }

  // todo xfc: remove duplicated code
  if (spectrus_mode == Spectrus_mode::Spectrus_MSA) {
	if (vm.count("msa-file") == 0)
		std::cerr << "For spectrus MSA, provide a msa file with --msa_file." << std::endl;

    std::string msa_file_path = vm["msa-file"].as<std::string>();
    MSA_one_letter_code msa;

    if (!msa.load(msa_file_path)) { return -1; }

    std::cout << "MSA\n";
    msa.print();
    std::cout << "\nalignment_index_to_chain_index\n";
    msa.print_alignment_index_to_chain_index();
    msa.setup_valid_alignment(0);
    std::cout << "\nvalid_alignment_index_to_chain_index\n";
    msa.print_valid_alignment_index_to_chain_index();

    Spectrus spectrus (chains, result_dir);
	spectrus.set_msa(&msa);


    spectrus.set_similarity_distance_threshold(vm["sim_threshold"].as<double>());
    spectrus.set_max_k(19);
    spectrus.set_verbose(vm["verbose"].as<bool>());

    spectrus.doit_all();
  } else {
    // if (vm["verbose"].as<bool>()) { stats_chain(*chains[0]); }

    Spectrus spectrus (chains, result_dir);
	spectrus.set_spectrus_mode(spectrus_mode);

    spectrus.set_similarity_distance_threshold(vm["sim_threshold"].as<double>());
    spectrus.set_contact_map_dist_threshold (vm["ncov_max_dist"].as<double>());
    spectrus.set_max_k(19);
    spectrus.set_verbose(vm["verbose"].as<bool>());

    spectrus.set_non_covalent_stiffness(vm["non_covalent_stiffness"].as<double>());
    spectrus.set_covalent_stiffness(vm["covalent_stiffness"].as<double>());
    spectrus.set_h_bond_stiffness(vm["h_bond_stiffness"].as<double>());

    spectrus.set_use_BDCSVD(not vm["use_Jacobi_SVD"].as<bool>());

    if (vm.count("dssp_file")) {
      spectrus.set_use_dssp(true);
      spectrus.set_dssp_fname(vm["dssp_file"].as<std::string>());
      spectrus.set_chain_id(vm["chain"].as<std::string>()[0]);
    }

    spectrus.doit_all();
  }
}
