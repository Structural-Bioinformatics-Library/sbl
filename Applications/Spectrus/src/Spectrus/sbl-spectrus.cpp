
#include <list>
#include <iostream>
#include <filesystem>
#include <sstream>
#include <fstream>
#include <iterator>
#include <algorithm>
#include <regex>

#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
#include <SBL/CSB/Particle_info_for_proteins.hpp>
#include <SBL/CSB/Polypeptide_chain_representation.hpp>
#include <SBL/CSB/Protein_representation.hpp>

#include <SBL/IO/Protein_representation_loader.hpp>

#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
#include <SBL/CSB/Conformation_traits_vector.hpp>

#include <SBL/CSB/Multiple_sequence_alignment_DS_filtered.hpp>
#include <SBL/CSB/Chains_residues_contiguous_indexer.hpp>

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

// Filter for MSA_DS and MDA_DS
typedef SBL::CSB::T_Chains_residues_contiguous_indexer<Polypeptide_chain_representation> Resids_presence_mapper;
// No filter
// typedef SBL::CSB::T_Multiple_sequence_alignment_DS<std::string, SBL::CSB::Residue_one_letter_code, float> MSA_one_letter_code;
// With filter
typedef SBL::CSB::T_Multiple_sequence_alignment_DS_filtered<std::string, SBL::CSB::Residue_one_letter_code, float, Resids_presence_mapper> MSA_one_letter_code;

class Spectrus_traits_class_sbl{
  public:
  typedef Polypeptide_chain_representation AA_Polypeptide_chain_representation;
  typedef MSA_one_letter_code Multiple_sequence_alignment;

};
typedef T_Spectrus<Spectrus_traits_class_sbl> Spectrus;

typedef Spectrus::Elastic_network_model Elastic_network_model;


void parse_command_line(int argc, char *argv[],boost::program_options::variables_map& vm,  Loader& loader)
{
  boost::program_options::options_description description("General Options");

  bool help = false;

  /*
  spectrus.set_contact_map_dist_threshold (vm["ncov-max-dist"].as<double>());
  spectrus.set_similarity_distance_threshold(vm["sim-max-dist"].as<double>());
  spectrus.set_min_k( vm["kmin"].as<unsigned>() );
  spectrus.set_max_k( vm["kmax"].as<unsigned>() );
  spectrus.set_verbose(vm["verbose"].as<bool>());
*/
  
  description.add_options()
    // ("stiffness-mode", boost::program_options::value<std::string>()->default_value("max"), "Stiffness mode: sum, max")
    // ("ncov-mode", boost::program_options::value<std::string>()->default_value("soft"), "NCOV interaction mode: soft, hard")
    // ("msa-dashes", boost::program_options::value<unsigned>()->default_value(0), "Max num dashes in a column of the MSA")
    // ("dmax-similarities", boost::program_options::value<double>(&Spectrus::s_dmax_similarities)->default_value(9.),  "Dmax or similarities")

    ("mode", boost::program_options::value<std::string>()->default_value("DM"), "Mode: MSA, DM, ENM")
    
    ("msa-fpath", boost::program_options::value<std::string>(), "Multiple sequence alignment in a fasta file")
    ("structures-fpath", boost::program_options::value<std::string>(), "File containing a list of PDB/mmCIF filenames plus chains in the directory of the file passed as argument")
      
    ("output-dir,r", boost::program_options::value<std::string>(), "Output directory")

    ("stiffness-cov", boost::program_options::value<double>()->default_value(2.), "Stiffness of covalent bonds") // 10
    ("stiffness-ncov", boost::program_options::value<double>()->default_value(1.), "Stiffness of non covalent bonds") // 1
    ("stiffness-hbond", boost::program_options::value<double>()->default_value(1.), "Stiffness of hydrogen bonds (only used if --dssp-file is set)")
    ("dssp-fpath,d", boost::program_options::value<std::string>(), "path to a dssp file")
    
    ("dzero", boost::program_options::value<double>(&Elastic_network_model::s_d0)->default_value(8.), "ENM d0")
    ("sigma", boost::program_options::value<double>(&Elastic_network_model::s_sigma)->default_value(1.), "ENM sigma")
      
    ("dmax-contacts",     boost::program_options::value<double>(&Spectrus::s_dmax_contacts)->default_value(9.), "Dmax for contacts")
    
    ("kmin", boost::program_options::value<unsigned>(&Spectrus::s_min_k)->default_value(2), "Min num of clusters")
    ("kmax", boost::program_options::value<unsigned>(&Spectrus::s_max_k)->default_value(10), "Max num of clusters")
    ("verbose,v", boost::program_options::bool_switch(&Spectrus::s_verbose)->implicit_value(true)->default_value(false), "print log messages")
    
    ("use-jacobi-svd,J", boost::program_options::bool_switch()->implicit_value(true)->default_value(false), "use Jacobi EigenSolver instead of BDCSVD")

    ("help,h", boost::program_options::bool_switch(&help)->implicit_value(true)->default_value(false), "Print this help message");

  description.add( loader.add_options() );

  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);

  if(argc == 1 || help) {
    std::cout << description << std::endl;
    exit(EXIT_FAILURE);
  }
}

std::vector<std::tuple<std::string, std::string, std::string>> pdb_fpath_id_chain__vec;

std::string change_suffix(std::string fname, std::string nsuffix){
  std::regex regex("\\.pdb$");
  return std::regex_replace(fname, regex, nsuffix);
}

bool load_structures_list_file(std::string& structures_fpath){
  std::ifstream ifs(structures_fpath);

  unsigned file_count = 0;
  for (std::string line ; std::getline(ifs,line);) {
    if (line[0] != '#') {
      unsigned sep = line.find(" ");
      std::string path = line.substr(0,sep); // eg "1URZ.pdb"
      std::string pdb_id = change_suffix(path, std::string(""));
      std::string pdb_chain = line.substr(sep+1);// eg 'A'

	  /* Exple: pdb_parent_path
		 $3 = filesystem::path "/user/fcazals/home/projects/proj-soft/sbl/Applications/Spectrus/data/datasets/class_II_fusion/1URZ.pdb" = {[root-directory] = "/", [1] = "user", [2] = "fcazals", [3] = "home", [4] = "projects",
		 [5] = "proj-soft", [6]k = "sbl", [7] = "Applications", [8] = "Spectrus", [9] = "data", [10] = "datasets",
		 [11] = "class_II_fusion", [12] = "1URZ.pdb"}
	  */
	  // directory containing the alignment files and the individual PDB files
	  // NB: recompute parent_path each time to avoid the accumulation of file suffixes at the end
	  std::filesystem::path pdb_parent_path = std::filesystem::path(structures_fpath).parent_path();
      pdb_parent_path /= std::filesystem::path(path); // operator /=  appends the filename 1URZ.pdb to the prefix
      std::filesystem::directory_entry pdb_file_entry(pdb_parent_path);

      if (!pdb_file_entry.exists() || !pdb_file_entry.is_regular_file()){
        std::cerr << "Pdb file "<< line <<" is invalid" << std::endl;
        return false;
      }

      if (pdb_chain.length() != 1){
        std::cerr << "One chain id must be provided : " << line << std::endl;
        return false;
      }
      // Exple pair in the vector
      // first = "/home/fcazals/projects/proj-soft/sbl/Applications/Spectrus/data/datasets/class_II_fusion/1URZ.pdb",
      // second = "A"}}
      pdb_fpath_id_chain__vec.push_back(std::make_tuple(std::filesystem::canonical(pdb_parent_path).string(), pdb_id, pdb_chain));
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

  // add spectrus options and parse command line
  // bool help  = false;
  boost::program_options::variables_map vm;
  parse_command_line(argv, argc, vm, loader);

  // Spectrus mode
  Spectrus_mode spectrus_mode = Spectrus_mode::Spectrus_DM;//default
  if (vm.count("mode")){
	  std::string tmp =   vm["mode"].as<std::string>();
	  if (tmp == "MSA") spectrus_mode = Spectrus_mode::Spectrus_MSA;
	  else if (tmp == "DM")  spectrus_mode = Spectrus_mode::Spectrus_DM;
	  else if (tmp == "ENM") spectrus_mode = Spectrus_mode::Spectrus_ENM;
	  else {std::cerr << "Spectrus mode unknown.  exiting.\n"; exit(0); }
  }
  if (vm.count("msa-fpath")>0) spectrus_mode = Spectrus_mode::Spectrus_MSA;
  
  // stiffness mode: max imposed
  SBL::CSB::ENM_stiffness_mode stiffness_mode = SBL::CSB::ENM_weights_max;
  /*
  if (vm.count("stiffness-mode")){
	std::string tmp =  vm["stiffness-mode"].as<std::string>();
	if (tmp == "sum") stiffness_mode = SBL::CSB::ENM_weights_sum;
	else if (tmp != "max")
	  {std::cerr << "ENM stiffness mode unknown: " << tmp  << " .exiting.\n"; exit(0); }
  }
  */

  // structures_fpath for MSA has priority over a single pdb file
  if (vm.count("structures-fpath")) {
	std::string structures_fpath = vm["structures-fpath"].as<std::string>();
	load_structures_list_file(structures_fpath);
  }
  else {
	auto& files = mcsl.get_loaded_file_paths();
	auto& chains = mcsl.get_loaded_chains();
	std::size_t nb_files = files.size();
	if (nb_files == 0) { std::cerr << "Set msa-subspec" << std::endl; return -1; }

	std::size_t nb_chains = chains.size();
	if(nb_files != nb_chains) { std::cerr << "As many chains as files must be provided" << std::endl; return -1; }
	
	for(std::size_t i = 0; i < nb_files; ++i) {
	  if(chains[i].size() == 0) { std::cerr << "Chains must be set." << std::endl; return -1; }
	  
	  std::filesystem::path fn = std::filesystem::path(files[i]).filename();
	  std::string pdb_id = change_suffix(fn, std::string(""));
	  pdb_fpath_id_chain__vec.push_back( std::make_tuple( files[i], pdb_id, chains[i][0]));
	}
  }//end else

  // output_dir_path
  std::filesystem::path result_dir_path;
  if (vm.count("output-dir"))    result_dir_path = std::filesystem::path(vm["output-dir"].as<std::string>());
  else     result_dir_path = std::filesystem::path("./results-default");

  if (!std::filesystem::directory_entry(result_dir_path).is_directory()){
    if (!std::filesystem::create_directories(result_dir_path)){
      std::cerr << "error creating directory " << result_dir_path << std::endl;
      return -1;
    }
  }
  std::string result_dir = std::filesystem::canonical(result_dir_path).string();

  // Prepare the pieces of info to be passed to Spectrus
  std::cout << "Pdb files found : \n";
  unsigned i = 0;
  std::vector<std::string> my_files;
  std::vector<std::string> my_pdb_ids;
  std::vector< std::vector<std::string> > my_chains;
  for (auto& pdb_fpath_id_chain_triple : pdb_fpath_id_chain__vec ){
    std::cout << "Collected " << std::get<0>(pdb_fpath_id_chain_triple) << " " \
	      << std::get<1>(pdb_fpath_id_chain_triple) << " " << std::get<2>(pdb_fpath_id_chain_triple) << "\n";
    
    // {"/path/toto1.pdb", ""}
    //mcsl.set_loaded_file_paths( {pdb_fpath_id_chain_triple.first} );
    // {{'A', 'B', } }  if 2 chains for the 1st file
    //mcsl.set_loaded_chains( {{pdb_fpath_id_chain_triple.second}} );
    my_files.push_back(std::get<0>(pdb_fpath_id_chain_triple));
    my_pdb_ids.push_back(std::get<1>(pdb_fpath_id_chain_triple));
    
    std::vector<std::string> pdb_file_chains; pdb_file_chains.push_back(std::get<2>(pdb_fpath_id_chain_triple));
    my_chains.push_back( pdb_file_chains );
    i++;
  }
  std::cout << std::endl;

  // arg is an array {"/path/file1.pdb", "/path/to/file2.pdb"} or a std::vec
  mcsl.set_loaded_file_paths(my_files);
  // arg is an array of arrays, or a vector of vectors
  mcsl.set_loaded_chains(my_chains);

  mcsl.set_loaded_hetatoms(false);
  mcsl.set_loaded_water(false);
  mcsl.set_allow_incomplete_chains(true);
  // mcsl.set_occupancy_factor(1);

   
  // 1. Load the chains and prepare the struct filters
  //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
  bool b = loader.load(vm["verbose"].as<bool>(), std::cout);
  if (!b) {
    std::cout << "error while loading pdb files" << std::endl;
    return -1;
  }

  // Load the chains
  std::vector<const Polypeptide_chain_representation*> pcrep_chains;
  for(auto& protein : loader.get_protein_representations()) {
    pcrep_chains.push_back( &(protein->chains_begin()->second) );
  }
  // Prepare the struct filters -- one per chain
  Resids_presence_mapper chains_filter(pcrep_chains);
  
  // 2. MSA and valid indices 
  //ii-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=-=
  MSA_one_letter_code msa;
  msa.set_unit_filter(&chains_filter); // positions valid in MSA but with missing res in structures: discarded
  
  // unsigned max_num_dashes = vm["msa-dashes"].as<unsigned>(); // 0 imposed
  unsigned max_num_dashes = 0;
  if (spectrus_mode == Spectrus_mode::Spectrus_MSA){
    if (vm.count("msa-fpath") == 0) std::cerr << "For spectrus MSA/FLUCT, provide a msa file with --msa_file." << std::endl;
    std::string msa_file_path = vm["msa-fpath"].as<std::string>();
    if (!msa.load(msa_file_path)) { return -1; }
    
    msa.setup_valid_alignment(max_num_dashes); 
    
    if (vm["verbose"].as<bool>()){
    msa.set_verbose(true);
    std::cout << "MSA\n";
    msa.print();
    msa.print_alignment_index_to_sequence_index();
    msa.print_valid_alignment_index_to_sequence_index();
    }
  }
  // Mode: ENM or DM
  else{
    assert( pcrep_chains.size() == 1);
    std::string seq = chains_filter.get_seq_of_chain(0);
    msa.store_unique_seq("dummy_seq", seq);
    msa.setup_valid_alignment(0); // max_num_dashes);
  }

  // Common options
  Spectrus spectrus(my_pdb_ids, pcrep_chains, result_dir);
  spectrus.set_spectrus_mode(spectrus_mode);
  spectrus.set_msa(&msa);

  /*
  spectrus.set_contact_map_dist_threshold (vm["ncov-max-dist"].as<double>());
  spectrus.set_similarity_distance_threshold(vm["sim-max-dist"].as<double>());
  spectrus.set_min_k( vm["kmin"].as<unsigned>() );
  spectrus.set_max_k( vm["kmax"].as<unsigned>() );
  spectrus.set_verbose(vm["verbose"].as<bool>());
  */
  
  // Specific options
  if (spectrus_mode == Spectrus_mode::Spectrus_MSA){
  }
  // modes DM or ENM: single structure used
  else	{
    spectrus.set_spectrus_mode(spectrus_mode);
    spectrus.set_stiffness_mode(stiffness_mode);
    spectrus.set_covalent_stiffness(vm["stiffness-cov"].as<double>());
    spectrus.set_non_covalent_stiffness(vm["stiffness-ncov"].as<double>());
    spectrus.set_hbond_stiffness(vm["stiffness-hbond"].as<double>());
    spectrus.set_use_BDCSVD(not vm["use-jacobi-svd"].as<bool>());

    if (vm.count("dssp-fpath")) {
      spectrus.set_use_dssp(true);
      spectrus.set_dssp_fname(vm["dssp-fpath"].as<std::string>());
    }
  }// DM or ENM
  
  spectrus.doit_all();
}
