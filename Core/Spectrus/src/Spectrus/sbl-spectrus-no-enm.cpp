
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

#include <SBL/IO/Protein_representation_loader.hpp>

//#include<SBL/CSB/Multiple_sequence_alignment_polypeptide_representation.hpp>

#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
#include <SBL/Models/Conformation_traits_vector.hpp>

#include <SBL/IO/Protein_representation_loader.hpp>
#include <SBL/CSB/Spectrus.hpp>

#include <SBL/CSB/Multiple_sequence_alignment_DS.hpp>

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
    ("pdb_file,f", boost::program_options::value<std::string>(), "path to a sing pdb file")
    ("chain,c", boost::program_options::value<std::string>(), "chain to select in pdb_file")
    ("pdb_path_file,p", boost::program_options::value<std::string>(), "File containing on each line the path of a pdb file (required if mode = MSA)")
    ("mode,s", boost::program_options::value<std::string>(), "Mode: MSA, ENM-Hessian, ENM-fluctuat")
    //("pdb_directory,d", boost::program_options::value<std::string>(), "Path to a directory containing all the pdb files")
    ("help,h", boost::program_options::bool_switch(&help)->implicit_value(true)->default_value(false), "Print this help message");

  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);

  if (vm.count("mode")){
    const std::map<std::string,Spectrus_mode> mode_string_to_mode = {
      {"MSA", Spectrus_mode::Spectrus_MSA},
      {"ENM-Hessian",Spectrus_mode::Spectrus_ENM_hessian},
      {"ENM-fluctuat",Spectrus_mode::Spectrus_ENM_fluctuations}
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
  if (vm.count("msa_file")==1 && spectrus_mode != Spectrus_mode::Spectrus_MSA){
    std::cerr << "--msa_file was provided but the mode provided does not require a msa file\n"
      << "msa file will not be used" << std::endl;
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
      exit(EXIT_SUCCESS);
    }
}

bool load_pdb_directory(std::string& pdb_directory, std::vector<std::string>& pdb_file_path_vec)
{
  std::filesystem::path pdb_dir_path(pdb_directory);
  std::filesystem::directory_entry pdb_dir_entry(pdb_dir_path);
  if (!pdb_dir_entry.exists() || !pdb_dir_entry.is_directory()){
    std::cerr << "Pdb directory is invalid" << std::endl;
    return false;
  }
  unsigned file_count = 0;
  for (std::filesystem::directory_entry pdb_entry : std::filesystem::directory_iterator(pdb_dir_path)){
    if (pdb_entry.is_regular_file() && pdb_entry.path().extension() == ".pdb"){
      std::cout << "addind " << std::filesystem::canonical(pdb_entry.path()) << std::endl;
      pdb_file_path_vec.push_back(std::filesystem::canonical(pdb_entry.path()).string());
      ++file_count;
    }
  }

  if (file_count == 0){
    std::cerr << "pdb directory is empty" << std::endl;
    return false;
  }

  return true;
}

bool load_pdb_path_file(
  std::string& pdb_path_file, 
  std::vector<std::pair<std::string,std::string>>& pdb_file_path_vec)
{
  std::ifstream ifs(pdb_path_file);
  unsigned file_count = 0;
  for (std::string line ; std::getline(ifs,line);){
    if (line[0] != '#'){

      unsigned sep = line.find(" ");
      std::string path = line.substr(0,sep);
      std::string chain = line.substr(sep+1);

      std::filesystem::path pdb_path(path);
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


int main(int argv, char** argc){

  boost::program_options::variables_map vm;
  Spectrus_mode spectrus_mode = Spectrus_mode::Spectrus_MSA;
  parse_command_line(argv, argc, vm, spectrus_mode);

  std::vector<std::pair<std::string,std::string>> pdb_file_path_vec;

  if (vm.count("pdb_path_file")){
    std::string pdb_path_file = vm["pdb_path_file"].as<std::string>();
    load_pdb_path_file(pdb_path_file,pdb_file_path_vec);
  }
  else {
    pdb_file_path_vec.push_back(
      std::make_pair(
        vm["pdb_file"].as<std::string>(),
        vm["chain"].as<std::string>()));
  }

  Loader loader;
  std::cout << "Pdb files found : \n";
  unsigned i = 0;
  for (auto& path_chain_pair : pdb_file_path_vec ){
    std::cout << path_chain_pair.first << "\n";
    loader.add_input_pdb_file(path_chain_pair.first);
    loader.set_loaded_chains(i,path_chain_pair.second);
    i++;
  }
  std::cout << std::endl;

  loader.set_loaded_hetatoms(false);
  loader.set_loaded_water(false);
  loader.set_allow_incomplete_chains(true);
  
  bool b = loader.load(true, std::cout);
  if(!b) {
    std::cout << "error while loading pdb files" << std::endl;
    return -1;
  }

  std::vector<Polypeptide_chain_representation*> chains;
  for (unsigned i = 0; i< loader.get_number_of_loaded_proteins();i++){
    chains.push_back(&(loader.get_protein(i).chains_begin()->second));
  }

  if (spectrus_mode == Spectrus_mode::Spectrus_MSA){
    std::string msa_file_path = vm["msa_file"].as<std::string>();
    MSA_one_letter_code msa;
    if (!msa.load(msa_file_path)){
      return -1;
    }
    msa.print();
    msa.print_alignment_index_to_chain_index();

    Spectrus spectrus (chains,&msa);
    spectrus.doit_all();
  }
  else{
    Spectrus spectrus (chains,spectrus_mode);
    spectrus.doit_all();
  }
}
