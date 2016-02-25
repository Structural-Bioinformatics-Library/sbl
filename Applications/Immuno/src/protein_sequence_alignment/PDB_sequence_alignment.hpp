// file PDB_sequence_alignment.hpp

#ifndef _PDB_SEQUENCE_ALIGNMENT_HPP_
#define _PDB_SEQUENCE_ALIGNMENT_HPP_

#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <boost/assign/list_of.hpp>
#include <map>
#include <cstdlib>
#include <cassert>

#include <SBL/Models/PDB_file_loader.hpp>

  
template <class Alignment_traits> 
class T_PDB_sequence_alignment{

private:
  typedef typename ESBTL::Molecular_system<ESBTL::Default_system_items, CGAL::Point_3<CGAL::Filtered_kernel<ESBTL::CGAL::Kernel_with_atom<double> > > > Molecular_system;
  typedef typename Alignment_traits::Alignment_algorithm Alignment_algorithm;
  // typedef typename Alignment_traits::Alignment_loader Alignment_loader;
    
private:
  struct less_than_atom_name
  {
    inline bool operator() (const Molecular_system::Residue::Atoms_iterator e1,
			    const Molecular_system::Residue::Atoms_iterator e2)
    {
      return (e1->atom_name() < e2->atom_name());
    }
  };

private:
  boost::program_options::options_description options;
  SBL::Models::T_PDB_file_loader<> *file_loader;
  std::pair<char, char> chain_ids;
  std::string outdir_and_prefix;

  // take care of running and parsing the alignment
  Alignment_algorithm *aligner;
  // Alignment_loader align_loader;

  // how to represent gaps in the containers
  char gap_symbol;

  // specific model number per file
  unsigned model_number1, model_number2;

  // amino acid one-letter representation
  std::vector<std::pair<char, char> > residue_matches;
  std::vector<std::pair<std::string, std::string> >   residue_seq_pos_matches;  
  std::vector<std::pair<char, char> > residue_mismatches;
  std::vector<std::pair<char, char> > residue_gap_mismatches;
  // atom serial number
  std::vector<std::pair<unsigned, unsigned> > atom_matches;

  // three letters code to one letter code
  const static std::map<std::string, char> _t_to_o;

  // proportion of matches
  double match_proportion;

  bool verbose;

private:
  void _get_sequences_from_PDB(std::pair<std::string, std::string> &sequences);
  void _match_residues_and_atoms(std::pair<std::string, std::string> &aligned_sequences);
  void _match_atoms_serial_numbers(Molecular_system::Chain::Residues_iterator it1,
				   Molecular_system::Chain::Residues_iterator t2);
  char _three_letters_to_one_letter_aa_code(std::string &tlc);

public:
  
  T_PDB_sequence_alignment(SBL::Models::T_PDB_file_loader<> *file_loader_ = new SBL::Models::T_PDB_file_loader<>,
			   std::pair<char, char> chain_ids_ = std::pair<char, char>(),
			   unsigned mn1_= 1,
			   unsigned mn2_ = 1,
			   bool verbose_ = false
			   ):
    options(boost::program_options::options_description("General options")),
    file_loader(file_loader_),
    chain_ids(chain_ids_),
    aligner(new Alignment_algorithm),
    // align_loader(Alignment_loader()),
    // gap_symbol(this->align_loader.get_gap_symbol()),
    gap_symbol('-'),
    model_number1(mn1_),
    model_number2(mn2_),
    residue_matches(std::vector<std::pair<char, char> >()),
    residue_seq_pos_matches(std::vector<std::pair<std::string, std::string> >()), 
    residue_mismatches(std::vector<std::pair<char, char> >()),
    residue_gap_mismatches(std::vector<std::pair<char, char> >()),
    atom_matches(std::vector<std::pair<unsigned, unsigned> >()),
    verbose(verbose_)
  {
    
    this->options.add_options()
      ("help,h", "Print this help message")
      
      ("output-dir-and-prefix",
       boost::program_options::value<std::string>(&this->outdir_and_prefix)->default_value("results"),
       "Output directory and file prefix as \"outdir/exp1_param1\"")
      
      ("model-number1",
       boost::program_options::value<unsigned>(&this->model_number1)->default_value(1),
       "Model number to be used for the first file")
      
      ("model-number2",
       boost::program_options::value<unsigned>(&this->model_number2)->default_value(1),
       "Model number to be used for the second file")

      ("verbose,v",
       boost::program_options::value<bool>(&this->verbose)->default_value(false)->implicit_value(true),
       "Verbose output");
  }
  
  ~T_PDB_sequence_alignment(void)
  {
    delete file_loader;
    delete aligner;      
  }
 
  void parse_command_line(int argc, char **argv);
  void align(void);

  void write_atom_matchings(void);
  void write_residue_matchings(void);
  double get_match_proportion(void);

  // accessors
  const std::pair<char, char> get_chain_ids(void) const{return this->chain_ids;}
  const std::string get_outdir_and_prefix(void) const{return this->outdir_and_prefix;}

  std::vector<std::pair<char, char> >& get_residue_matches(void){return this->residue_matches;}
  const std::vector<std::pair<char, char> >& get_residue_matches(void) const{return this->residue_matches;}
  unsigned get_number_of_residue_matches(){return this->residue_matches.size();}

  std::vector<std::pair<std::string, std::string> >& get_residue_seq_pos_matches(void){return this->residue_seq_pos_matches;}
  const std::vector<std::pair<std::string, std::string> >& get_residue_seq_pos_matches(void) const{return this->residue_seq_pos_matches;}

  std::vector<std::pair<char, char> >& get_residue_mismatches(void){return this->residue_mismatches;}
  const std::vector<std::pair<char, char> >& get_residue_mismatches(void) const{return this->residue_mismatches;}
  unsigned get_number_of_residue_mismatches(){return this->residue_mismatches.size();}

  std::vector<std::pair<char, char> >& get_gap_residue_mismatches(void){return this->residue_gap_mismatches;}
  const std::vector<std::pair<char, char> >& get_residue_gap_mismatches(void) const{return this->residue_gap_mismatches;}
  unsigned get_number_of_residue_gap_mismatches(){return this->residue_gap_mismatches.size();}
  
  std::vector<std::pair<unsigned, unsigned> >& get_atom_matches(void){return this->atom_matches;}
  const std::vector<std::pair<unsigned, unsigned> >& get_atom_matches(void) const{return this->atom_matches;}
  unsigned get_number_of_atom_matches(){return this->atom_matches.size();}

};


// implementation

template <class Alignment_traits> 
const std::map<std::string, char>
T_PDB_sequence_alignment<Alignment_traits>::_t_to_o = 
  boost::assign::map_list_of("ALA",'A') ("CYS",'C') ("ASP",'D') 
  ("GLU",'E') ("PHE",'F') ("GLY",'G') ("HIS",'H') ("ILE",'I') 
  ("LYS",'K') ("LEU",'L') ("MET",'M') ("ASN",'N') ("PRO",'P') 
  ("GLN",'Q') ("ARG",'R') ("SER",'S') ("THR",'T') ("VAL",'V') 
  ("TRP",'W') ("TYR",'Y');


template <class Alignment_traits>
void 
T_PDB_sequence_alignment<Alignment_traits>::parse_command_line(int argc, char **argv)
{
  std::string error_msg;  
  
  // options from the file_loader
  boost::program_options::options_description desc = this->options;
  // add extra options
  desc.add(this->file_loader->add_options());
  desc.add(this->aligner->get_options());
    
  // parse and store values
  boost::program_options::command_line_parser parser(argc, argv);
  boost::program_options::variables_map vm;
  parser.allow_unregistered().options(desc);
  boost::program_options::parsed_options parsed = parser.run();
  boost::program_options::store(parsed, vm); 
  boost::program_options::notify(vm); // recognized options
  std::vector<std::string> unknown_options = boost::program_options::collect_unrecognized(parsed.options, boost::program_options::include_positional);
  
  // Checks
  if (vm.count("help"))
    {
      std::cout << desc << std::endl;
      std::exit(EXIT_SUCCESS);
    }
  if (!this->file_loader->check_options(error_msg))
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
  
  // get_options() reinitializes set_loaded_water to true, so we set it off here
  this->file_loader->set_loaded_water(false);
  
  // we can only align two chains
  assert(this->file_loader->get_loaded_chains(0) != "");
  assert(this->file_loader->get_loaded_chains(1) != ""); 
  this->chain_ids = std::make_pair(this->file_loader->get_loaded_chains(0)[0],
				   this->file_loader->get_loaded_chains(1)[0]);
}


// public interface
template <class Alignment_traits>
void 
T_PDB_sequence_alignment<Alignment_traits>::align(void)
{
  std::pair<std::string, std::string> sequences;
  std::pair<std::string, std::string> aligned_sequences;
  std::map<std::string, float> stats;
  this->_get_sequences_from_PDB(sequences);
  // this->aligner->run_alignment(sequences);
  // this->align_loader.set_alignment_file_path(this->aligner->get_output_alignment_path());
  // this->align_loader.read_alignment_and_statistics(aligned_sequences, stats);
  // this->aligner->clean_temporary_files(); 
  this->aligner->align(sequences.first, sequences.second, aligned_sequences);
  this->_match_residues_and_atoms(aligned_sequences);
  this->match_proportion = this->get_match_proportion();
  // DEBUG
  // std::cout << sequences.first << std::endl;
  // std::cout << sequences.second << std::endl;
  // std::cout << "--" << std::endl;
  // std::cout << aligned_sequences.first << std::endl;
  // std::cout << aligned_sequences.second << std::endl;
}

template <class Alignment_traits>    
void
T_PDB_sequence_alignment<Alignment_traits>::write_atom_matchings(void)
{
  std::stringstream ss;
  ss << this->outdir_and_prefix << "_atom_matchings.txt";
  std::string atom_matchings_filename = ss.str();
  std::ofstream atoms_ofs(atom_matchings_filename.c_str());
  assert(atoms_ofs.good());

  atoms_ofs << "# Residue sequence identity: " <<  this->match_proportion << std::endl;
  atoms_ofs << "# chains " << this->chain_ids.first << " " << this->chain_ids.second  << std::endl;
    
  atoms_ofs << std::endl << "# Atom matches" << std::endl;

  for (unsigned i = 0; i < this->atom_matches.size(); i++)
    {
      std::pair<unsigned, unsigned> p = this->atom_matches[i];
      atoms_ofs << p.first << " " << p.second  << std::endl;
    }
  atoms_ofs.close();
}

template <class Alignment_traits>    
void
T_PDB_sequence_alignment<Alignment_traits>::write_residue_matchings(void)
{
  std::stringstream ss;
  ss << outdir_and_prefix << "_residue_matchings.txt";
  std::string residue_matchings_filename = ss.str();
  std::ofstream residues_ofs(residue_matchings_filename.c_str());
  assert(residues_ofs.good());

  residues_ofs << "# Residue sequence identity: " <<  this->match_proportion << std::endl;
  residues_ofs << "# chains " << this->chain_ids.first << " " << this->chain_ids.second  << std::endl;

  residues_ofs << std::endl << "# Residue matches" << std::endl;

  for (unsigned i = 0; i < this->residue_seq_pos_matches.size(); i++)
    {
      std::pair<std::string, std::string> p = this->residue_seq_pos_matches[i];
      residues_ofs << p.first << " " << p.second  << std::endl;
    }
  residues_ofs.close();
}

template <class Alignment_traits>    
double
T_PDB_sequence_alignment<Alignment_traits>::get_match_proportion(void)
{
  unsigned match = this->residue_matches.size();
  unsigned mismatch = this->residue_mismatches.size();
  unsigned gmismatch = this->residue_gap_mismatches.size();
  unsigned total = match + mismatch + gmismatch;
  return static_cast<double>(match) / total;
}


// internal methods

template <class Alignment_traits> 
char 
T_PDB_sequence_alignment<Alignment_traits>::_three_letters_to_one_letter_aa_code(std::string &tlc)
{
  std::map<std::string, char>::const_iterator it = this->_t_to_o.find(tlc);
  if (it == this->_t_to_o.end())
    {
      std::cerr << "Three_letters_to_one_letter_aa_code::operator() Error: Unknown residue: " 
		<< tlc << std::endl;
      std::exit(EXIT_FAILURE);
    }
  return it->second;
}  

// extract the residue sequences from two PDB files
template <class Alignment_traits>
void 
T_PDB_sequence_alignment<Alignment_traits>::_get_sequences_from_PDB(std::pair<std::string, std::string> &sequences)
{
  this->file_loader->load(false, std::cerr);
  
  // checks
  if (this->file_loader->get_number_of_loaded_geometric_models() != 2)
    {
      std::cerr << "error: exactly two files should be provided" << std::endl;
      std::exit(EXIT_FAILURE);
    }  

  // first sequence
  std::stringstream ss1;
  Molecular_system::Model mol_mod1 = this->file_loader->get_geometric_model(0, this->model_number1);
  Molecular_system::Chain mol_chain1 = mol_mod1.get_chain(this->chain_ids.first);

  // iterators on the residues of the chain
  Molecular_system::Chain::Residues_iterator it1 = mol_chain1.residues_begin(), end1 = mol_chain1.residues_end();  
  // convert and store the sequence
  for (; it1 != end1; ++it1)
    ss1 << this->_three_letters_to_one_letter_aa_code((*it1).residue_name());

  // second sequence
  std::stringstream ss2;
  Molecular_system::Model mol_mod2 = this->file_loader->get_geometric_model(1, this->model_number2);
  Molecular_system::Chain mol_chain2 = mol_mod2.get_chain(this->chain_ids.second);

  // iterators on the residues of the chain
  Molecular_system::Chain::Residues_iterator it2 = mol_chain2.residues_begin(), end2 = mol_chain2.residues_end();  
  // convert and store the sequence
  for (; it2 != end2; ++it2)
    ss2 << this->_three_letters_to_one_letter_aa_code((*it2).residue_name());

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

// return the atom serial number of matching atoms in residues.  This
// assumes both residues are the same. One cannot match the atoms in a
// Gly with those in a Trp.
template <class Alignment_traits>
void 
T_PDB_sequence_alignment<Alignment_traits>::_match_atoms_serial_numbers(Molecular_system::Chain::Residues_iterator rit1,
									Molecular_system::Chain::Residues_iterator rit2)
{
  assert(rit1->residue_name() == rit2->residue_name());

  if (rit1->number_of_atoms() != rit2->number_of_atoms())
    {
      if(this->verbose)
	{
	  std::cerr << "WARNING: Number of atoms mismatch between residues " 
		    << rit1->residue_sequence_number() << " and " 
		    << rit2->residue_sequence_number() << " (" 
		    << this->_three_letters_to_one_letter_aa_code(rit1->residue_name()) << " and " 
		    << this->_three_letters_to_one_letter_aa_code(rit2->residue_name())
		    << "): " <<  rit1->number_of_atoms() << " != "
		    << rit2->number_of_atoms() << std::endl;
	}
      return;
    }
  Molecular_system::Residue::Atoms_iterator ait1 = rit1->atoms_begin();
  Molecular_system::Residue::Atoms_iterator ait2 = rit2->atoms_begin();
  // If the atoms are numbered differently, we have to sort them by
  // name first and match them afterwards.
  // E.g.:
  // File 1:
  // ATOM     23  CD  PRO E   4      10.720 -15.117  19.226  1.00 20.90           C
  // ATOM     24  CG  PRO E   4      11.946 -14.499  18.577  1.00 33.19           C
  // File 2:
  // ATOM     23  CG  PRO E   4      11.946 -14.499  18.577  1.00 33.19           C  
  // ATOM     24  CD  PRO E   4      10.720 -15.117  19.226  1.00 20.90           C 
  std::vector<Molecular_system::Residue::Atoms_iterator> to_be_ordered1;
  std::vector<Molecular_system::Residue::Atoms_iterator> to_be_ordered2;

  // First, we try to match the atoms in the order they come in the file
  for(; ait1 != rit1->atoms_end(); ++ait1, ++ait2)
    {
      if (ait1->atom_name().compare("OXT") + ait2->atom_name().compare("OXT") == 0)
	continue;
      if (ait1->atom_name().compare(ait2->atom_name()) == 0)
	this->atom_matches.push_back(std::make_pair<unsigned, unsigned>(ait1->atom_serial_number(), 
									ait2->atom_serial_number()));
      // the atoms have a different name, put them in a list to be sorted latter
      else
	{
	  to_be_ordered1.push_back(ait1);
	  to_be_ordered2.push_back(ait2);
	}
    }
  // reorder the atoms by name and try to match them
  std::sort(to_be_ordered1.begin(), to_be_ordered1.end(), less_than_atom_name());
  std::sort(to_be_ordered2.begin(), to_be_ordered2.end(), less_than_atom_name());      
  for (unsigned i = 0; i < to_be_ordered1.size(); i++)
    {
      if (to_be_ordered1[i]->atom_name().compare(to_be_ordered2[i]->atom_name()) == 0)      
	this->atom_matches.push_back(std::make_pair<unsigned, unsigned>(to_be_ordered1[i]->atom_serial_number(), 
									to_be_ordered2[i]->atom_serial_number()));
    }
}

template <class Alignment_traits>
void 
T_PDB_sequence_alignment<Alignment_traits>::_match_residues_and_atoms(std::pair<std::string, std::string> &aligned_sequences)
{
  assert(aligned_sequences.first.size() == aligned_sequences.second.size());
  assert(this->file_loader->get_number_of_loaded_geometric_models() == 2);

  Molecular_system::Model mol_mod_1 = this->file_loader->get_geometric_model(0, this->model_number1);
  Molecular_system::Chain mol_chain_1 = mol_mod_1.get_chain(this->chain_ids.first);
  Molecular_system::Chain::Residues_iterator rit1 = mol_chain_1.residues_begin();

  Molecular_system::Model mol_mod_2 = this->file_loader->get_geometric_model(1, this->model_number2);
  Molecular_system::Chain mol_chain_2 = mol_mod_2.get_chain(this->chain_ids.second);
  Molecular_system::Chain::Residues_iterator rit2 = mol_chain_2.residues_begin();

  for (unsigned i = 0; i < aligned_sequences.first.size(); i++)
    {
      // residue match: match the atoms, go to next residue in the PDB
      if (aligned_sequences.first[i] == aligned_sequences.second[i])
	{
	  assert(rit1 != mol_chain_1.residues_end());
	  assert(rit2 != mol_chain_2.residues_end());
	  this->residue_matches.push_back(std::make_pair<char, char>(this->_three_letters_to_one_letter_aa_code(rit1->residue_name()), 
								     this->_three_letters_to_one_letter_aa_code(rit2->residue_name())));
	
	  std::stringstream ss;
	  if (rit1->insertion_code() == ' ')
	    ss << rit1->residue_sequence_number() << ".-";
	  else
	    ss << rit1->residue_sequence_number() << "." << rit1->insertion_code();
	  std::string position1 = ss.str();
	  
	  ss.str("");
	  ss.clear();
	  if (rit2->insertion_code() == ' ')
	    ss << rit2->residue_sequence_number() << ".-";
	  else
	    ss << rit2->residue_sequence_number() << "." << rit2->insertion_code();
	  std::string position2 = ss.str();
	  
	  this->residue_seq_pos_matches.push_back(std::make_pair<std::string, std::string>(position1, 
											   position2));
	  this->_match_atoms_serial_numbers(rit1, rit2);
	  ++rit1;
	  ++rit2;
	}
      // gap in sequence 0: only move to the next residue in the PBD of sequence 1
      else if (aligned_sequences.first[i] == this->gap_symbol)
	{
	  assert(rit2 != mol_chain_2.residues_end());
	  this->residue_gap_mismatches.push_back(std::make_pair<char, char>(this->gap_symbol, 
									    this->_three_letters_to_one_letter_aa_code(rit2->residue_name())));
	  ++rit2;
	}
      // gap in sequence 1: only move to the next residue in the PBD of sequence 0
      else if (aligned_sequences.second[i] == this->gap_symbol)
	{
	  assert(rit1 != mol_chain_1.residues_end());
	  this->residue_gap_mismatches.push_back(std::make_pair<char, char>(this->_three_letters_to_one_letter_aa_code(rit1->residue_name()), 
									    this->gap_symbol));
	  ++rit1;
	}
      // mismatch: go to next residue in the PDB
      else
	{
	  assert(rit1 != mol_chain_1.residues_end());
	  assert(rit2 != mol_chain_2.residues_end());
	  // record the mismatch
	  this->residue_mismatches.push_back(std::make_pair<char, char>(this->_three_letters_to_one_letter_aa_code(rit1->residue_name()), 
									this->_three_letters_to_one_letter_aa_code(rit2->residue_name())));
	  //std::cout << (*rit1).residue_name()
	  //<< (*rit2).residue_name() << std::endl;
	  ++rit1;
	  ++rit2;
	}	 
    }

  /*
  // DEBUG  
  // compute the total number of atoms in the first chain (should be the bound partner here)
  unsigned nb_atoms = 0;
  for(Molecular_system::Chain::Residues_iterator rit = mol_chain_1.residues_begin();
      rit != mol_chain_1.residues_end(); ++rit)
	for(Molecular_system::Residue::Atoms_iterator ait = rit->atoms_begin(); 
	    ait != rit->atoms_end(); ++ait)
	  nb_atoms++;

  // if ((static_cast<double>(this->atom_matches.size()) / nb_atoms) < 0.5){
    std::cerr << "Reported atoms" << static_cast<double>(this->atom_matches.size()) / nb_atoms << std::endl;
    // std::fstream ofs("low_id_seqs.txt", std::ios::app);
    std::cerr << this->chain_ids.first << ": " <<  aligned_sequences.first << std::endl;
    std::cerr << this->chain_ids.second << ": " <<  aligned_sequences.second << std::endl
	<< std::endl;
    // ofs.close();
    // }
    */
}


#endif // _PDB_SEQUENCE_ALIGNMENT_HPP_
