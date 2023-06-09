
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

#include <SBL/CSB/Multiple_sequence_alignment_DS.hpp>

#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
#include <SBL/Models/Conformation_traits_vector.hpp>

#include <SBL/IO/Protein_representation_loader.h>
#include <SBL/CSB/Spectrus_no_ENM.hpp>

// Existing
//i===============================================================================

typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>                               Particle_traits;
typedef typename Particle_traits::Molecular_system                                        Molecular_system;
typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>                           Particle_info;
typedef SBL::CSB::T_Particle_info_traits<Particle_info>                                   Particle_info_traits;

typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                           Covalent_structure;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure> Covalent_structure_builder;

typedef std::vector<double>                                                               Conformation;

typedef SBL::CSB::T_Molecular_primitive_internal_coordinates
<Conformation, Covalent_structure>                                                        Internal_coordinates;

typedef SBL::CSB::T_Polypeptide_chain_representation <Particle_traits, Covalent_structure, Conformation>   Polypeptide_chain_representation;

typedef SBL::CSB::T_Protein_representation<Polypeptide_chain_representation> Protein_representation;

typedef SBL::IO::T_Protein_representation_loader<Protein_representation> Loader;

typedef SBL::CSB::T_Multiple_sequence_alignment_DS<std::string, SBL::CSB::Residue_one_letter_code, float> MSA_one_letter_code;


class Spectrus_traits_class_sbl{
  public:
  typedef Polypeptide_chain_representation AA_Polypeptide_chain_representation;

};
typedef T_Spectrus_no_enm<Spectrus_traits_class_sbl, MSA_one_letter_code> Spectrus_no_enm;


void parse_command_line(int argc, char *argv[],boost::program_options::variables_map& vm)
{
  boost::program_options::options_description description("Options");

  bool help = false;
  
  description.add_options()
    ("msa_file,m", boost::program_options::value<std::string>(), "Multiple sequence alignment in a fasta file")
    ("pdb_path_file,f", boost::program_options::value<std::string>(), "File containing on each line the path of a pdb file")
    ("pdb_directory,d", boost::program_options::value<std::string>(), "Path to a directory containing all the pdb files")
    ("help,h", boost::program_options::bool_switch(&help)->implicit_value(true)->default_value(false), "Print this help message");

  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);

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

bool load_pdb_path_file(std::string& pdb_path_file, std::vector<std::string>& pdb_file_path_vec)
{
  
  std::ifstream ifs(pdb_path_file);
  unsigned file_count = 0;
  for (std::string line ; std::getline(ifs,line);){
    if (line[0] != '#'){
      std::filesystem::path pdb_path(line);
      std::filesystem::directory_entry pdb_file_entry(pdb_path);
      if (!pdb_file_entry.exists() || !pdb_file_entry.is_regular_file()){
        std::cerr << "Pdb file "<<line<<" is invalid" << std::endl;
        return false;
      }
      pdb_file_path_vec.push_back(std::filesystem::canonical(pdb_path).string());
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
  
  Loader loader;
  boost::program_options::variables_map vm;
  parse_command_line(argv, argc, vm);

  if (vm.count("msa_file")!=1){
    std::cerr << "Specify 1 msa file" << std::endl;
    return -1;
  }
  std::string msa_file_path = vm["msa_file"].as<std::string>();

  MSA_one_letter_code msa;
  if (!msa.load(msa_file_path)){
    return -1;
  }

  msa.print();
  msa.print_alignment_index_to_chain_index();
  

  std::vector<std::string> pdb_file_path_vec;

  if (vm.count("pdb_directory")){
    std::string pdb_directory = vm["pdb_directory"].as<std::string>();
    load_pdb_directory(pdb_directory,pdb_file_path_vec);
  }

  if (vm.count("pdb_path_file")){
    std::string pdb_path_file = vm["pdb_path_file"].as<std::string>();
    load_pdb_path_file(pdb_path_file,pdb_file_path_vec);
  }
  
  std::cout << "Pdb files found : \n";
  for (auto& path : pdb_file_path_vec ){
    std::cout << path << "\n";
  }
  std::cout << std::endl;

  auto& msl = loader.get_molecular_system_loader();
  msl.set_loaded_file_paths(pdb_file_path_vec);
  

  bool b = loader.load(true, std::cout);
  if(!b) {
    std::cout << "error while loading pdb files" << std::endl;
    return -1;
  }

  // Let's assume each pdb file only contains one polypeptide
  // Todo : ask which polypeptide to use in the input

  std::vector<Polypeptide_chain_representation &> chains;
  for (Protein_representation* prot : loader.get_protein_representations()){
    chains.push_back(prot->chains_begin()->second);
  }

  Spectrus_no_enm spectrus (chains,msa);
}
