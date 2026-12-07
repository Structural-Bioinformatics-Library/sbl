
#include <list>
#include <iostream>
#include <filesystem>
#include <sstream>
#include <fstream>
#include <iterator>
#include <algorithm>
#include <regex>

/*
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
#include <SBL/CSB/Particle_info_proteins.hpp>
#include <SBL/CSB/Polypeptide_chain_representation.hpp>
#include <SBL/CSB/Protein_representation.hpp>
#include <SBL/IO/Protein_representation_loader.hpp>
*/

#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
#include <SBL/CSB/Conformation_traits_vector.hpp>

// From Atom to Protein
#include <SBL/CSB/Protein_representation_instantiations.hpp>

#include <SBL/CSB/Multiple_sequence_alignment_DS_filtered.hpp>
#include <SBL/CSB/Chains_residues_contiguous_indexer.hpp>

#include "Spectraldom.hpp"

// Existing
//i===============================================================================
/*
typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>                               Particle_traits;
typedef typename Particle_traits::Molecular_system                                        Molecular_system;
typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>                           Particle_info;
typedef SBL::CSB::T_Particle_info_traits<Particle_info>                                   Particle_info_traits;
typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                           Covalent_structure;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure> Covalent_structure_builder;
typedef std::vector<double>                                                               Conformation;
typedef SBL::CSB::T_Polypeptide_chain_representation <Particle_traits, Covalent_structure, Conformation>   Polypeptide_chain_representation;
typedef SBL::CSB::T_Protein_representation<Polypeptide_chain_representation> Protein_representation;
typedef SBL::IO::T_Protein_representation_loader<Protein_representation> Protein_rep_loader;
*/

typedef SBL::CSB::Protein_representation_HIT                              Protein_representation;
typedef SBL::CSB::Protein_loader_HIT                                      Protein_loader;

typedef typename Protein_representation::Conformation_type Conformation;
typedef typename Protein_representation::Polypeptide_chain Polypeptide_chain;


// Filter for MSA_DS and MDA_DS
typedef SBL::CSB::T_Chains_residues_contiguous_indexer<Polypeptide_chain> Resids_presence_mapper;
// No filter
// typedef SBL::CSB::T_Multiple_sequence_alignment_DS<std::string, SBL::CSB::Residue_one_letter_code, float> MSA_one_letter_code;
// With filter
typedef SBL::CSB::T_Multiple_sequence_alignment_DS_filtered<std::string, SBL::CSB::Residue_one_letter_code, float, Resids_presence_mapper> MSA_one_letter_code;

class Spectraldom_traits_class_sbl{
  public:
  typedef Polypeptide_chain AA_Polypeptide_chain;
  typedef MSA_one_letter_code Multiple_sequence_alignment;

};
typedef T_Spectraldom<Spectraldom_traits_class_sbl> Spectraldom;

typedef Spectraldom::Elastic_network_model Elastic_network_model;

void dump_vm(const boost::program_options::variables_map& vm) {
    for (auto& kv : vm) {
        std::cout << kv.first << " = ";
        try {
            std::cout << kv.second.as<std::string>();
        } catch(...) {}
        std::cout << "\n";
    }
}

void parse_command_line(int argc, char *argv[],boost::program_options::variables_map& vm,  Protein_loader& loader)
{
  boost::program_options::options_description description("General Options");
  bool help = false;
  description.add_options()
    // ("ncov-mode", boost::program_options::value<std::string>()->default_value("soft"), "NCOV interaction mode: soft, hard")
    // ("msa-dashes", boost::program_options::value<unsigned>()->default_value(0), "Max num dashes in a column of the MSA")
    ("mode", boost::program_options::value<std::string>()->default_value("DM"), "Mode: MSA, DM, ENM")
    ("msa-fpath", boost::program_options::value<std::string>(), "Filepath for the multiple sequence alignment in fasta format")
    ("structures-fpath", boost::program_options::value<std::string>(), "Filepath of the file containing a list of pairs filepath of PDB/mmCIF file + associated chain")

    ("output-dir,r", boost::program_options::value<std::string>(), "Output directory")

    ("dmax-contacts",     boost::program_options::value<double>(&Spectraldom::s_dmax_contacts)->default_value(10.), "Dmax distance for non covalent contacts")
    ("stiffness-cov", boost::program_options::value<double>()->default_value(10.), "Stiffness for covalent contacts") // 10
    ("stiffness-ncov", boost::program_options::value<double>()->default_value(1.), "Stiffness for non-covalent covalent contacts") // 1
    ("stiffness-hbond", boost::program_options::value<double>()->default_value(0.5), "Stiffness for hydrogen bonds")
    ("sse", boost::program_options::bool_switch(&Spectraldom::s_use_SSE)->implicit_value(true)->default_value(false), "Use SSE info from PDB or mmCIF header to define h-bonds")
    ("dssp-fpath", boost::program_options::value<std::string>(), "Filepath to a dssp file")
    ("stiffness-mode", boost::program_options::value<std::string>(&Elastic_network_model::s_stiffness_mode_str)->default_value("max"), "Stiffness mode: sum or max")

    ("dzero", boost::program_options::value<double>(&Elastic_network_model::s_d0)->default_value(4.5), "Distance d0 used to soften the stiffnesses")
    ("sigma", boost::program_options::value<double>(&Elastic_network_model::s_sigma)->default_value(0.5), "Stdev used to soften the stiffnesses")

    ("kmin", boost::program_options::value<unsigned>(&Spectraldom::s_min_k)->default_value(2), "Min num of clusters")
    ("kmax", boost::program_options::value<unsigned>(&Spectraldom::s_max_k)->default_value(10), "Max num of clusters")

    ("verbose,v", boost::program_options::bool_switch(&Spectraldom::s_verbose)->implicit_value(true)->default_value(false), "print log messages")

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

std::vector<std::tuple<std::string, std::string>> pdbfpath_chainid_vec;

std::string change_suffix(std::string fname, std::string nsuffix){
  // Replace a terminal .pdb/.cif suffix (optionally compressed) with nsuffix
  // Examples: 1abc.pdb -> 1abc, 1abc.cif -> 1abc, 1abc.pdb.gz -> 1abc
  std::regex regex("\\.(pdb|cif)(\\.gz)?$", std::regex_constants::icase);
  return std::regex_replace(fname, regex, nsuffix);
}

bool load_structures_list_file(std::string& structures_fpath){
  // Exple structures_fpath
  // queyras23-fcazals> cat 1ggg-1wdn/1ggg-1wdn.txt
  // data/DB-molecular-motions/1ggg.pdb A
  // data/DB-molecular-motions/1wdn.pdb A
  std::ifstream ifs(structures_fpath);

  unsigned file_count = 0;
  for (std::string line ; std::getline(ifs,line);) {
    if (line[0] != '#') {

      std::regex regex("\\s+");
      std::sregex_token_iterator it(line.cbegin(), line.cend(), regex, -1);
      std::vector<std::string> output;
      std::copy(it, std::sregex_token_iterator(), std::back_inserter(output));
      assert(output.size() == 2); // fpath and chainid

      std::string pdb_fpath = output[0];
      std::string pdb_chain = output[1];
      //std::string parent_path = std::filesystem::path(pdb_fpath).parent_path().string();
      //std::string pdb_filename = std::filesystem::path(pdb_fpath).filename().string();

      std::filesystem::directory_entry pdb_fpath_system(pdb_fpath);
      if (!pdb_fpath_system.exists() || !pdb_fpath_system.is_regular_file()){
        std::cerr << "Pdb file "<< line <<" is invalid" << std::endl;
        return false;
      }

      if (pdb_chain.length() != 1){
        std::cerr << "One chain id must be provided : " << line << std::endl;
        return false;
      }
	  pdbfpath_chainid_vec.push_back(std::make_tuple(pdb_fpath, pdb_chain));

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

  Protein_loader loader;
  Protein_loader::Molecular_covalent_structure_loader& mcsl = loader.get_molecular_covalent_structure_loader();
  
  // add spectraldom options and parse command line
  // bool help  = false;
  boost::program_options::variables_map vm;
  parse_command_line(argv, argc, vm, loader);
  mcsl.transfer_options();
  
  // Spectraldom mode
  Spectraldom_mode spectraldom_mode = Spectraldom_mode::Spectraldom_DM;//default
  if (vm.count("mode")){
	  std::string tmp =   vm["mode"].as<std::string>();
	  if (tmp == "MSA") spectraldom_mode = Spectraldom_mode::Spectraldom_MSA;
	  else if (tmp == "DM")  spectraldom_mode = Spectraldom_mode::Spectraldom_DM;
	  else if (tmp == "ENM") spectraldom_mode = Spectraldom_mode::Spectraldom_ENM;
	  else {std::cerr << "Spectraldom mode unknown.  exiting.\n"; exit(0); }
  }
  if (vm.count("msa-fpath")>0) spectraldom_mode = Spectraldom_mode::Spectraldom_MSA;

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
	  pdbfpath_chainid_vec.push_back( std::make_tuple( files[i], chains[i][0]));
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

  // Prepare the pieces of info to be passed to Spectraldom
  std::cout << "Pdb files found : \n";
  unsigned i = 0;
  std::vector<std::string> my_files;
  std::vector<std::string> my_pdb_ids;
  std::vector< std::vector<std::string> > my_chains;

  for (auto& fpath_chain : pdbfpath_chainid_vec ){
    std::cout << "Collected " << std::get<0>(fpath_chain) << " " << std::get<1>(fpath_chain) << "\n";

    my_files.push_back(std::get<0>(fpath_chain));

    std::string pdbid = change_suffix(std::filesystem::path(std::get<0>(fpath_chain)).filename().string(), std::string(""));
    my_pdb_ids.push_back(pdbid);

    std::vector<std::string> pdb_file_chains; pdb_file_chains.push_back( std::get<1>(fpath_chain) );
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
  std::vector<const Polypeptide_chain*> pcrep_chains;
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
  if (spectraldom_mode == Spectraldom_mode::Spectraldom_MSA){
    if (vm.count("msa-fpath") == 0) std::cerr << "For spectraldom MSA/FLUCT, provide a msa file with --msa_file." << std::endl;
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
    std::string seq = chains_filter.get_seq_of_chain(0); unsigned nn = seq.length();
    msa.store_unique_seq("dummy_seq", seq);
    msa.setup_valid_alignment(0); // max_num_dashes);
  }

  // Common options
  Spectraldom spectraldom(my_pdb_ids, pcrep_chains, result_dir);
  spectraldom.set_spectraldom_mode(spectraldom_mode);
  spectraldom.set_msa(&msa);

  /*
  spectraldom.set_contact_map_dist_threshold (vm["ncov-max-dist"].as<double>());
  spectraldom.set_similarity_distance_threshold(vm["sim-max-dist"].as<double>());
  spectraldom.set_min_k( vm["kmin"].as<unsigned>() );
  spectraldom.set_max_k( vm["kmax"].as<unsigned>() );
  spectraldom.set_verbose(vm["verbose"].as<bool>());
  */

  // Specific options
  if (spectraldom_mode == Spectraldom_mode::Spectraldom_MSA){
  }
  // modes DM or ENM: single structure used
  else	{
    spectraldom.set_spectraldom_mode(spectraldom_mode);
    spectraldom.set_covalent_stiffness(vm["stiffness-cov"].as<double>());
    spectraldom.set_non_covalent_stiffness(vm["stiffness-ncov"].as<double>());
    spectraldom.set_hbond_stiffness(vm["stiffness-hbond"].as<double>());
    spectraldom.set_use_BDCSVD(not vm["use-jacobi-svd"].as<bool>());

    if (vm.count("dssp-fpath"))
      spectraldom.set_dssp_fname(vm["dssp-fpath"].as<std::string>());
  }// DM or ENM

  spectraldom.doit_all();
}
