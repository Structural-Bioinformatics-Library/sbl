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

#include "Emboss_needle_markx10_alignment_traits.hpp"


template <class Alignment_traits> 
class T_PDB_sequence_alignment{

private:
  typedef typename ESBTL::Molecular_system<ESBTL::Default_system_items, CGAL::Point_3<CGAL::Filtered_kernel<ESBTL::CGAL::Kernel_with_atom<double> > > > Molecular_system;
  typedef typename Alignment_traits::Alignment_algorithm Alignment_algorithm;
  typedef typename Alignment_traits::Alignment_loader Alignment_loader;

  boost::program_options::options_description options;
  SBL::Models::T_PDB_file_loader<> *file_loader;
  std::vector<char> chain_ids;
  std::string outdir_and_prefix;
  bool verbose;

  // take care of running and parsing the alignment
  Alignment_algorithm *aligner;
  Alignment_loader align_loader;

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

private:
  void _get_sequences_from_PDB(std::vector<std::string> &sequences);
  void _match_residues_and_atoms(std::vector<std::string> &aligned_sequences);
  void _match_atoms_serial_numbers(Molecular_system::Chain::Residues_iterator it1,
				   Molecular_system::Chain::Residues_iterator t2);
  char _three_letters_to_one_letter_aa_code(std::string tlc);

public:
  
  T_PDB_sequence_alignment(SBL::Models::T_PDB_file_loader<> *file_loader_ = new SBL::Models::T_PDB_file_loader<>,
			   std::vector<char> chain_ids_ = std::vector<char>(),
			   Alignment_algorithm *aligner_ = new Alignment_algorithm,
			   Alignment_loader align_loader_ = Alignment_loader(),
			   char gap_symbol_ = '-',
			   unsigned mn1_= 1,
			   unsigned mn2_ = 1,
			   bool verbose_ = false
			   ):
    options(boost::program_options::options_description("General options")),
    file_loader(file_loader_),
    chain_ids(chain_ids_),
    aligner(aligner_),
    align_loader(align_loader_),
    gap_symbol(gap_symbol_),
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
       boost::program_options::value<std::string>(&this->outdir_and_prefix)->default_value(""),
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
  const std::vector<char> get_chain_ids(void) const{return this->chain_ids;}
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
      exit(EXIT_SUCCESS);
    }
  if (!this->file_loader->check_options(error_msg))
    {
      std::cerr << error_msg << std::endl;
      exit(EXIT_FAILURE);
    }
  if (!unknown_options.empty())
    {
      std::cerr << "Error: unrecognized option(s): ";
      std::copy(unknown_options.begin(), unknown_options.end(),
		std::ostream_iterator<std::string>(std::cerr," "));
      std::cerr << "\n";
      exit(EXIT_FAILURE);
    }
  
  // get_options() reinitializes set_loaded_water to true, so we set it off here
  this->file_loader->set_loaded_water(false);
  
  // we can only align two chains
  for(int i = 0; i < 2 ; i++)
    {
      std::string tmp_chain_id = this->file_loader->get_loaded_chains(i);
      assert(tmp_chain_id != ""); 
      // a chains consists in a single character
      this->chain_ids.push_back(tmp_chain_id[0]);
    }
}


// public interface
template <class Alignment_traits>
void 
T_PDB_sequence_alignment<Alignment_traits>::align(void)
{
  std::vector<std::string> sequences;
  std::vector<std::string> aligned_sequences;
  std::map<std::string, float> stats;
  this->file_loader->load(false, std::cerr);
  this->_get_sequences_from_PDB(sequences);
  this->aligner->run_alignment(sequences);
  this->align_loader.set_alignment_file_path(this->aligner->get_output_alignment_path());
  this->align_loader.read_alignment_and_statistics(aligned_sequences, stats);
  this->_match_residues_and_atoms(aligned_sequences);
  this->aligner->clean_temporary_files();
  this->match_proportion = this->get_match_proportion();

  // DEBUG
  // for (unsigned i = 0; i < aligned_sequences.size(); i++)
  //   {
  //     std::cout << aligned_sequences[i] << std::endl;
  //   }
}

template <class Alignment_traits>    
void
T_PDB_sequence_alignment<Alignment_traits>::write_atom_matchings(void)
{
  std::stringstream ss;
  ss << this->outdir_and_prefix << "_atom_matchings.txt";
  std::string atom_matchings_filename = ss.str();
  std::ofstream atoms_ofs(atom_matchings_filename.c_str());
  assert(atoms_ofs.good);

  atoms_ofs << "# Identity: " <<  this->match_proportion << std::endl;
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
  assert(residues_ofs.good);

  residues_ofs << "# Identity: " <<  this->match_proportion << std::endl;
  residues_ofs << "# chains " << this->chain_ids[0] << " " << this->chain_ids[1]  << std::endl;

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
T_PDB_sequence_alignment<Alignment_traits>::_three_letters_to_one_letter_aa_code(std::string tlc)
{
  std::map<std::string, char>::const_iterator it = this->_t_to_o.find(tlc);
  if (it == this->_t_to_o.end())
    {
      std::cerr << "Three_letters_to_one_letter_aa_code::operator() Error: Unknown residue: " 
		<< tlc << std::endl;
      exit(EXIT_FAILURE);
    }
  return it->second;
}  



// extract the residue sequences from two PDB files
template <class Alignment_traits>
void 
T_PDB_sequence_alignment<Alignment_traits>::_get_sequences_from_PDB(std::vector<std::string> &sequences)
{  
  // checks
  if (this->file_loader->get_number_of_loaded_geometric_models() != 2)
    {
      std::cerr << "error: exactly two files should be provided" << std::endl;
      exit(EXIT_FAILURE);
    }  
  if (this->chain_ids.size() != 2)
    {
      std::cerr << "error: exactly two chains IDs should be provided" << std::endl;
      exit(EXIT_FAILURE);
    }

  // for each (of the two mandatory) file(s)?
  for (unsigned i = 0; i < this->file_loader->get_number_of_loaded_geometric_models(); i++)
    {
      std::stringstream ss;
      // either i == 0 or i == 1; see checks above
      unsigned model_number = (i == 0 ? this->model_number1 : this->model_number2);
     
      // get all data from the file
      Molecular_system::Model mol_mod = this->file_loader->get_geometric_model(i, model_number);
      Molecular_system::Chain mol_chain = mol_mod.get_chain(this->chain_ids[i]);
      
      // iterators on the residues of the chain
      Molecular_system::Chain::Residues_iterator it = mol_chain.residues_begin(), end = mol_chain.residues_end();  
      // convert and store the sequence
      for (; it != end; ++it)
	ss << this->_three_letters_to_one_letter_aa_code((*it).residue_name());
      sequences.push_back(ss.str());
    }
  // DEBUG
  // for (unsigned i = 0; i < sequences.size(); i++)
  //   std::cout << sequences[i] << std::endl;
}

// return the atom serial number of matching atoms in residues.
// Warning: this assumes same residues. One cannot match the atoms in
// a Gly with those in a Trp.
template <class Alignment_traits>
void 
T_PDB_sequence_alignment<Alignment_traits>::_match_atoms_serial_numbers(Molecular_system::Chain::Residues_iterator rit1,
									Molecular_system::Chain::Residues_iterator rit2)
{
  assert(rit1->residue_name() == rit2->residue_name());

  if (this->verbose && rit1->number_of_atoms() != rit2->number_of_atoms())
    {
      std::cerr << "WARNING: Number of atoms mismatch between residues " 
		<< rit1->residue_sequence_number() << " and " 
		<< rit2->residue_sequence_number() << " (" 
		<< this->_three_letters_to_one_letter_aa_code(rit1->residue_name()) << " and " 
		<< this->_three_letters_to_one_letter_aa_code(rit2->residue_name())
		<< "): " <<  rit1->number_of_atoms() << " != "
		<< rit2->number_of_atoms() << std::endl;
      return;
    }
  Molecular_system::Residue::Atoms_iterator ait1 = rit1->atoms_begin();
  Molecular_system::Residue::Atoms_iterator ait2 = rit2->atoms_begin();
  for(; ait1 != rit1->atoms_end(); ++ait1, ++ait2)
    {
      this->atom_matches.push_back(std::make_pair<unsigned, unsigned>(ait1->atom_serial_number(), 
								      ait2->atom_serial_number()));
      //DEBUG
      // std::cout << "   " << ait1->atom_name() << " " << ait1->atom_serial_number() 
      // 	<< " <-> " << ait2->atom_name() << " " << ait2->atom_serial_number() 
      // 	<< std::endl;
    }

}

template <class Alignment_traits>
void 
T_PDB_sequence_alignment<Alignment_traits>::_match_residues_and_atoms(std::vector<std::string> &aligned_sequences)
{
  assert(aligned_sequences.size() == 2);
  assert(aligned_sequences[0].size() == aligned_sequences[1].size());
  assert(this->file_loader->get_number_of_loaded_geometric_models() == 2);
  assert(this->chain_ids.size() == 2);

  Molecular_system::Model mol_mod_1 = this->file_loader->get_geometric_model(0, this->model_number1);
  Molecular_system::Chain mol_chain_1 = mol_mod_1.get_chain(this->chain_ids[0]);
  Molecular_system::Chain::Residues_iterator rit1 = mol_chain_1.residues_begin();

  Molecular_system::Model mol_mod_2 = this->file_loader->get_geometric_model(1, this->model_number2);
  Molecular_system::Chain mol_chain_2 = mol_mod_2.get_chain(this->chain_ids[1]);
  Molecular_system::Chain::Residues_iterator rit2 = mol_chain_2.residues_begin();

  for (unsigned i = 0; i < aligned_sequences[0].size(); i++)
    {
      // residue match: match the atoms, go to next residue in the PDB
      if (aligned_sequences[0][i] == aligned_sequences[1][i])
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
      else if (aligned_sequences[0][i] == this->align_loader.get_gap_symbol())
	{
	  assert(rit2 != mol_chain_2.residues_end());
	  this->residue_gap_mismatches.push_back(std::make_pair<char, char>(this->gap_symbol, 
									    this->_three_letters_to_one_letter_aa_code(rit2->residue_name())));
	  ++rit2;
	}
      // gap in sequence 1: only move to the next residue in the PBD of sequence 0
      else if (aligned_sequences[1][i] == this->align_loader.get_gap_symbol())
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
    std::cerr << this->chain_ids[0] << ": " <<  aligned_sequences[0] << std::endl;
    std::cerr << this->chain_ids[1] << ": " <<  aligned_sequences[1] << std::endl
	<< std::endl;
    // ofs.close();
    // }
    */
}


#endif // _PDB_SEQUENCE_ALIGNMENT_HPP_
