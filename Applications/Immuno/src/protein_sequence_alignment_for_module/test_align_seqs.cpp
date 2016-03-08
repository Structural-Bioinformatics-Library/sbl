// file main.cpp

#include "Seqan_sequence_alignment_traits.hpp"
#include "sequences_alignment.hpp"
#include "PDB_residues_and_atoms_matching.hpp"

// TODO: use the minimal header: ESBTL
#include <SBL/Models/PDB_file_loader.hpp>

typedef typename ESBTL::Molecular_system<ESBTL::Default_system_items,
					 CGAL::Point_3<CGAL::Filtered_kernel<ESBTL::CGAL::Kernel_with_atom<double> > > > Molecular_system;


void parse_command_line(int argc, char **argv,
			boost::program_options::options_description & options,
			SBL::Models::T_PDB_file_loader<> file_loader);
  
void get_sequences_from_PDB(SBL::Models::T_PDB_file_loader<> & file_loader,
			    unsigned model_number1, unsigned model_number2,
			    std::pair<char, char> chain_ids,
			    std::pair<std::string, std::string> & sequences);


int main (int argc, char** argv)
{
  SBL::Models::T_PDB_file_loader<> file_loader;
  T_sequences_alignment<Seqan_sequence_alignment_traits> alignment;
  std::pair<char, char> chain_ids;
  unsigned model_number1, model_number2;
  std::pair<std::string, std::string> sequences;
    
  boost::program_options::options_description options("General options");
  options.add_options()
    ("help,h", "Print this help message")
      
    // ("output-dir-and-prefix",
    //  boost::program_options::value<std::string>(&this->outdir_and_prefix)->default_value("results"),
    //  "Output directory and file prefix as \"outdir/exp1_param1\"")
      
    ("model-number1",
     boost::program_options::value<unsigned>(&model_number1)->default_value(1),
     "Model number to be used for the first file")
      
    ("model-number2",
     boost::program_options::value<unsigned>(&model_number2)->default_value(1),
     "Model number to be used for the second file");

    // ("verbose,v",
    //  boost::program_options::value<bool>(&this->verbose)->default_value(false)->implicit_value(true),
    //  "Verbose output");

    // add extra options
  options.add(file_loader.add_options());
  options.add(alignment.get_aligner().get_options());
  parse_command_line(argc, argv, options);
    
  file_loader.set_loaded_water(false);
  
  // we can only align two chains
  assert(file_loader.get_loaded_chains(0) != "");
  assert(file_loader.get_loaded_chains(1) != ""); 
  chain_ids = std::make_pair(file_loader.get_loaded_chains(0)[0],
			     file_loader.get_loaded_chains(1)[0]);
  
  get_sequences_from_PDB(file_loader,
			 model_number1, model_number2,
			 chain_ids, sequences);

  Molecular_system::Model mol_mod1 = file_loader.get_geometric_model(0, model_number1);
  Molecular_system::Chain mol_chain1 = mol_mod1.get_chain(chain_ids.first);
  Molecular_system::Model mol_mod2 = file_loader.get_geometric_model(0, model_number2);
  Molecular_system::Chain mol_chain2 = mol_mod2.get_chain(chain_ids.second);
    
  std::cout << sequences.first << std::endl;
  std::cout << sequences.second << std::endl;
  std::pair<std::string, std::string> aligned_seqs = alignment.align(sequences.first, sequences.second);

  for (unsigned i = 0; i < aligned_seqs.first.size(); i++)
    std::cout << aligned_seqs.first[i] << "-"
	      << aligned_seqs.second[i] << std::endl;
  std::cout << std::endl << alignment.get_match_proportion()  << std::endl;

  PDB_residues_and_atoms_matching<Molecular_system> matcher(mol_chain1, mol_chain2);
  
  return 0;
}


void parse_command_line(int argc, char **argv,
			boost::program_options::options_description & options,
			SBL::Models::T_PDB_file_loader<> file_loader)
{
  std::string error_msg;  
     
  // parse and store values
  boost::program_options::command_line_parser parser(argc, argv);
  boost::program_options::variables_map vm;
  parser.allow_unregistered().options(options);
  boost::program_options::parsed_options parsed = parser.run();
  boost::program_options::store(parsed, vm); 
  boost::program_options::notify(vm); // recognized options
  std::vector<std::string> unknown_options = boost::program_options::collect_unrecognized(parsed.options,
											  boost::program_options::include_positional);
  
  // Checks
  if (vm.count("help"))
    {
      std::cout << options << std::endl;
      std::exit(EXIT_SUCCESS);
    }
  if (!file_loader.check_options(error_msg))
    {
      std::cerr << error_msg << std::endl;
      std::exit(EXIT_FAILURE);
    }
  if (!unknown_options.empty())
    {
      std::cerr << "Error: unrecognized option(s): ";
      std::copy(unknown_options.begin(), unknown_options.end(),
		std::ostream_iterator<std::string>(std::cerr," "));
      std::cerr << "\n";
      std::exit(EXIT_FAILURE);
    }
}

void get_sequences_from_PDB(SBL::Models::T_PDB_file_loader<> & file_loader,
		       unsigned model_number1, unsigned model_number2,
		       std::pair<char, char> chain_ids,
		       std::pair<std::string, std::string> & sequences)
{
  file_loader.load(false, std::cerr);
  
  // checks
  if (file_loader.get_number_of_loaded_geometric_models() != 2)
    {
      std::cerr << "error: exactly two files should be provided" << std::endl;
      std::exit(EXIT_FAILURE);
    }  

  // first sequence
  std::stringstream ss1;
  Molecular_system::Model mol_mod1 = file_loader.get_geometric_model(0, model_number1);
  Molecular_system::Chain mol_chain1 = mol_mod1.get_chain(chain_ids.first);

  // iterators on the residues of the chain
  Molecular_system::Chain::Residues_iterator it1 = mol_chain1.residues_begin(), end1 = mol_chain1.residues_end();  
  // convert and store the sequence
  for (; it1 != end1; ++it1)
    ss1 << PDB_residues_and_atoms_matching::three_letters_to_one_letter_aa_code((*it1).residue_name());

  // second sequence
  std::stringstream ss2;
  Molecular_system::Model mol_mod2 = file_loader.get_geometric_model(1, model_number2);
  Molecular_system::Chain mol_chain2 = mol_mod2.get_chain(chain_ids.second);

  // iterators on the residues of the chain
  Molecular_system::Chain::Residues_iterator it2 = mol_chain2.residues_begin(), end2 = mol_chain2.residues_end();  
  // convert and store the sequence
  for (; it2 != end2; ++it2)
    ss2 << PDB_residues_and_atoms_matching::three_letters_to_one_letter_aa_code((*it2).residue_name());

  std::string str1 = ss1.str();
  std::string str2 = ss2.str();
  if (str1.empty() || str2.empty())
    {
      std::cerr << "T_PDB_sequence_alignment::_get_sequences_from_PDB() Error: "
		<< "could not load sequences (you should specify the chains with "
		<< "--load-chains)" << std::endl;
      std::exit(EXIT_FAILURE);
    }
  sequences = std::make_pair(str1, str2);
  
  // DEBUG
  // for (unsigned i = 0; i < sequences.size(); i++)
  //   std::cout << sequences[i] << std::endl;
}
