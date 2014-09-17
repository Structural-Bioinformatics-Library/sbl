#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <boost/assign/list_of.hpp>
#include <map>
#include <cstdlib>
#include <cassert>


#include <SBL/Models/PDB_file_loader.hpp>

// TODO: define traits for the output of alignment? (for parsing, gap character)
// TODO: alternate constructors
// TODO: setter functions for the member variables
// TODO: remove temporary files

class PDB_sequence_alignment{

private:
  typedef typename ESBTL::Molecular_system<ESBTL::Default_system_items, CGAL::Point_3<CGAL::Filtered_kernel<ESBTL::CGAL::Kernel_with_atom<double> > > > Molecular_system;
  SBL::Models::T_PDB_file_loader<> file_loader;
  std::vector<char> chain_ids;
  
  // amino acid one-letter representation
  std::vector<std::pair<char, char> > residue_matches;
  std::vector<std::pair<char, char> > residue_mismatches;
  std::vector<std::pair<char, char> > residue_gap_mismatches;
  // atom serial number
  std::vector<std::pair<unsigned, unsigned> > atom_matches;

  std::string output_alignment_fname;
  // gap symbol (in markx10 representation)
  char gap;
  // for Needle
  std::string score_matrix_fname;
  float gapopen, gapextend;

  // three letters code to one letter code
  const static std::map<std::string, char> _t_to_o;

private:
  void _get_sequences_from_PDB(std::vector<std::string> &sequences);
  void _align(std::vector<std::string> &sequences);
  void _get_alignment_from_markx10_fomat(std::vector<std::string> &aligned_sequences);
  void _match_residues_and_atoms(std::vector<std::string> &aligned_sequences);
  void _match_atoms_serial_numbers(Molecular_system::Chain::Residues_iterator it1,
				   Molecular_system::Chain::Residues_iterator t2);
  char _three_letters_to_one_letter_aa_code(std::string tlc);

public:
  
  // WARNING: untested 
  PDB_sequence_alignment(SBL::Models::T_PDB_file_loader<> file_loader_,
			 std::vector<char> chain_ids_,
			 std::vector<std::pair<char, char> > residue_matches_ = std::vector<std::pair<char, char> >(),
			 std::vector<std::pair<char, char> > residue_mismatches_ = std::vector<std::pair<char, char> >(),
			 std::vector<std::pair<char, char> > residue_gap_mismatches_ = std::vector<std::pair<char, char> >(),
			 std::vector<std::pair<unsigned, unsigned> > atom_matches_ = std::vector<std::pair<unsigned, unsigned> >(),
			 std::string output_alignment_fname_ = "_tmp_align.txt",
			 char gap_ = '-',
			 std::string score_matrix_fname_ = "id_matrix.txt",
			 float gapopen_ = 10,
			 float gapextend_ = 0.5
			 ): 
  file_loader(file_loader_),
    chain_ids(chain_ids_),
    residue_matches(residue_matches_),
    residue_mismatches(residue_mismatches_),
    residue_gap_mismatches(residue_gap_mismatches_),
    atom_matches(atom_matches_),
    output_alignment_fname(output_alignment_fname_),
    gap(gap_),
    score_matrix_fname(score_matrix_fname_),
    gapopen(gapopen_),
    gapextend(gapextend_)
  {};
  
  
  PDB_sequence_alignment():
    file_loader(SBL::Models::T_PDB_file_loader<>()),
    chain_ids(std::vector<char>()),
    residue_matches(std::vector<std::pair<char, char> >()),
    residue_mismatches(std::vector<std::pair<char, char> >()),
    residue_gap_mismatches(std::vector<std::pair<char, char> >()),
    output_alignment_fname("_tmp_align.txt"),
    gap('-'),
    score_matrix_fname("id_matrix.txt"),
    gapopen(10),
    gapextend(0.5)
  {}
  
  

  // accessors
  std::vector<std::pair<char, char> >& get_residue_matches(void){return this->residue_matches;}
  const std::vector<std::pair<char, char> >& get_residue_matches(void) const{return this->residue_matches;}
  unsigned get_number_of_residue_matches(){return this->residue_matches.size();}

  std::vector<std::pair<char, char> >& get_residue_mismatches(void){return this->residue_mismatches;}
  const std::vector<std::pair<char, char> >& get_residue_mismatches(void) const{return this->residue_mismatches;}
  unsigned get_number_of_residue_mismatches(){return this->residue_mismatches.size();}

  std::vector<std::pair<char, char> >& get_gap_residue_mismatches(void){return this->residue_gap_mismatches;}
  const std::vector<std::pair<char, char> >& get_residue_gap_mismatches(void) const{return this->residue_gap_mismatches;}
  unsigned get_number_of_residue_gap_mismatches(){return this->residue_gap_mismatches.size();}
  
  std::vector<std::pair<unsigned, unsigned> >& get_atom_matches(void){return this->atom_matches;}
  const std::vector<std::pair<unsigned, unsigned> >& get_atom_matches(void) const{return this->atom_matches;}
  unsigned get_number_of_atom_matches(){return this->atom_matches.size();}

  void parse_command_line(int argc, char **argv);
  void align(void);
  // match atoms()
};


// implementation
const std::map<std::string, char> PDB_sequence_alignment::_t_to_o = 
  boost::assign::map_list_of("ALA",'A') ("CYS",'C') ("ASP",'D') 
  ("GLU",'E') ("PHE",'F') ("GLY",'G') ("HIS",'H') ("ILE",'I') 
  ("LYS",'K') ("LEU",'L') ("MET",'M') ("ASN",'N') ("PRO",'P') 
  ("GLN",'Q') ("ARG",'R') ("SER",'S') ("THR",'T') ("VAL",'V') 
  ("TRP",'W') ("TYR",'Y');

char  PDB_sequence_alignment::_three_letters_to_one_letter_aa_code(std::string tlc){
  std::map<std::string, char>::const_iterator it = this->_t_to_o.find(tlc);
  if (it == this->_t_to_o.end())
    {
      std::cerr << "Three_letters_to_one_letter_aa_code::operator() Error: Unknown residue: " 
		<< tlc << std::endl;
      exit(EXIT_FAILURE);
    }
  return it->second;
}  

void PDB_sequence_alignment::parse_command_line(int argc, char **argv)
{
  std::string error_msg;  
  
  // options from the file_loader
  boost::program_options::options_description desc = *(this->file_loader.get_options());

  // add extra options
  desc.add_options()
    ("help,h", "produce this help message")
    ("chain-id,c", boost::program_options::value<std::vector<char> >(&this->chain_ids)->composing(), "Chains to be aligned (one per PDB file)")
    ("gapopen", boost::program_options::value<float>(&this->gapopen)->default_value(10), "For Emboss' Needle, see its documentation")
    ("gapextend", boost::program_options::value<float>(&this->gapextend)->default_value(0.5), "For Emboss' Needle, see its documentation")
    ("outfile", boost::program_options::value<std::string>(&this->output_alignment_fname)->default_value("_tmp_align.txt"), "For Emboss' Needle, see its documentation")
    ("datafile", boost::program_options::value<std::string>(&this->score_matrix_fname)->default_value("id_matrix.txt"), "For Emboss' Needle, see its documentation")
    ;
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
  if (!this->file_loader.check_options(error_msg))
    {
      std::cerr << error_msg << std::endl;
      exit(EXIT_FAILURE);
    }
  if (!unknown_options.empty())
    {
      std::cerr << "Fatal error: unrecognized option(s): ";
      std::copy(unknown_options.begin(), unknown_options.end(),
		std::ostream_iterator<std::string>(std::cerr," "));
      std::cerr << "\n";
      exit(EXIT_FAILURE);
    }
}

// extract the residue sequences from two PDB files
void  PDB_sequence_alignment::_get_sequences_from_PDB(std::vector<std::string> &sequences)
{  
  // checks
  if (this->file_loader.get_number_of_data() != 2)
    {
      std::cout << "error: two files should be provided" << std::endl;
      exit(EXIT_FAILURE);
    }  
  if (this->chain_ids.size() != 2)
    {
      std::cout << "error: two chains IDs should be provided" << std::endl;
      exit(EXIT_FAILURE);
    }

  // for each (of the two mandatory) file(s)
  for (unsigned i = 0; i < this->file_loader.get_number_of_data(); i++)
    {
      std::stringstream ss;
      // get all data from the file
      Molecular_system::Model mol_mod = this->file_loader.get_data(i).get_model(this->file_loader.get_model_number());
      // get the chain we are interested in
      Molecular_system::Chain mol_chain = mol_mod.get_chain(this->chain_ids[i]);
      // iterators on the residues of the chain
      Molecular_system::Chain::Residues_iterator it = mol_chain.residues_begin(),
	end = mol_chain.residues_end();  
      // convert and store the sequence
      for (; it != end; ++it)
	ss << this->_three_letters_to_one_letter_aa_code((*it).residue_name());
      sequences.push_back(ss.str());
    }
  // DEBUG
  //for (unsigned i = 0; i < sequences.size(); i++)
  //  std::cout << sequences[i] << std::endl;
}

// Create the files containing the sequences to be aligned
// Run Needle on those files
void PDB_sequence_alignment::_align(std::vector<std::string> &sequences)
{
  std::string exec("./EMBOSS-6.6.0/emboss/needle");
  std::stringstream ss;
  ss << " -gapopen " << this->gapopen << 
    " -gapextend " <<  this->gapextend << 
    " -outfile " << this->output_alignment_fname << 
    " -aformat_outfile markx10 -aglobal_outfile " << 
    " -datafile " <<  this->score_matrix_fname;
  std::string params(ss.str());
  std::string temp_file_prefix = "_tmp_sequence_file_", temp_file_suffix = ".fa";
  std::vector<std::string> temp_fnames;

  // create the sequence files
  for (unsigned i = 0; i < sequences.size(); i++)
    {
      std::stringstream ss;
      ss << temp_file_prefix << i << temp_file_suffix;
      std::string fname = ss.str();
      temp_fnames.push_back(fname);
      std::ofstream ofh(fname.c_str());
      assert(ofh.good());
      ofh << "> sequence-" << i << std::endl << sequences[i];
      ofh.close();
    }

  // build the command line
  std::string command(exec + " -asequence " + temp_fnames[0] + 
		      " -bsequence " + temp_fnames[1] + params);
  // DEBUG
  std::cout << "Running: " << command << std::endl;
  // run the commands line
  system(command.c_str());
}

// Read Needle's alignment (output in markx10 format) and store the
// identity eprcentage and sequence matching
void PDB_sequence_alignment::_get_alignment_from_markx10_fomat(std::vector<std::string> &aligned_sequences)
{
  std::ifstream align_fs(this->output_alignment_fname.c_str());
  assert(align_fs.good());
  std::string line;
  std::string current_seq;
  int seq_indx = -1;

  while (!align_fs.eof())
    {
      getline(align_fs, line);
      // we have reached a new sequence
      if (line.find(">sequence") == 0)
	{
	  // if this is not the first, push the last one
	  // in the container. It must be complete.
	  if (seq_indx > -1)
	    {
	      aligned_sequences.push_back(current_seq);
	      current_seq = "";
	    }
	  seq_indx++;
	}
      // this is the body of a sequence. Record it.
      else if (line[0] != '>' && line[0] != ';' 
	       && line[0] != '#' && line.size() != 0)
	{
	  current_seq += line;
	}
    }
  // push the last sequuence in the container
  aligned_sequences.push_back(current_seq);  
  align_fs.close();
}

// return the atom serial number of matching atoms in residues.
// Warning: this assumes same residues. One cannot match the atoms in
// a Gly with those in a Trp.
void PDB_sequence_alignment::_match_atoms_serial_numbers(Molecular_system::Chain::Residues_iterator rit1,
							 Molecular_system::Chain::Residues_iterator rit2)
{
  assert(rit1->residue_name() == rit2->residue_name());
  if (! (rit1->number_of_atoms() == rit2->number_of_atoms()))
    {
      std::cout << "WARNING: Number of atoms mismatch between residues " 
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
      //std::cout << "   " << ait1->atom_name() << " " << ait1->atom_serial_number() 
      //	<< " <-> " << ait2->atom_name() << " " << ait2->atom_serial_number() 
      //	<< std::endl;
    }

}


void PDB_sequence_alignment::_match_residues_and_atoms(std::vector<std::string> &aligned_sequences)
{
  assert(aligned_sequences[0].size() == aligned_sequences[1].size());
  
  Molecular_system::Model mol_mod_1 = this->file_loader.get_data(0).get_model(this->file_loader.get_model_number());
  Molecular_system::Chain mol_chain_1 = mol_mod_1.get_chain(this->chain_ids[0]);
  Molecular_system::Chain::Residues_iterator rit1 = mol_chain_1.residues_begin();

  Molecular_system::Model mol_mod_2 = this->file_loader.get_data(1).get_model(this->file_loader.get_model_number());
  Molecular_system::Chain mol_chain_2 = mol_mod_2.get_chain(this->chain_ids[1]);
  Molecular_system::Chain::Residues_iterator rit2 = mol_chain_2.residues_begin();

  for (unsigned i = 0; i < aligned_sequences[0].size(); i++)
    {
      // residue match: match the atoms, go to next residue in the PDB
      if (aligned_sequences[0][i] == aligned_sequences[1][i]){
	// DEBUG
	//std::cout << rit1->residue_name() << " "
	//	  << rit2->residue_name() << std::endl;
	// record the match
	this->residue_matches.push_back(std::make_pair<char, char>(this->_three_letters_to_one_letter_aa_code(rit1->residue_name()), 
								   this->_three_letters_to_one_letter_aa_code(rit2->residue_name())));
	this->_match_atoms_serial_numbers(rit1, rit2);
	++rit1;
	++rit2;
      }
      // gap in sequence 0: only move to the next residue in the PBD of sequence 1
      else if (aligned_sequences[0][i] == this->gap)
	{
	  // record the gap mismatch
	  this->residue_gap_mismatches.push_back(std::make_pair<char, char>('-', this->_three_letters_to_one_letter_aa_code(rit2->residue_name())));
	  ++rit2;
	}
      // gap in sequence 1: only move to the next residue in the PBD of sequence 0
      else if (aligned_sequences[1][i] == this->gap)
	{
	  // record the gap mismatch
	  this->residue_gap_mismatches.push_back(std::make_pair<char, char>(this->_three_letters_to_one_letter_aa_code(rit1->residue_name()), '-'));
	  ++rit1;
	}
      // mismatch: go to next residue in the PDB
      else
	{
	  // record the mismatch
	  this->residue_mismatches.push_back(std::make_pair<char, char>(this->_three_letters_to_one_letter_aa_code(rit1->residue_name()), 
									this->_three_letters_to_one_letter_aa_code(rit2->residue_name())));
	  //std::cout << (*rit1).residue_name()
	  //<< (*rit2).residue_name() << std::endl;
	  ++rit1;
	  ++rit2;
	}	 
    }
}


// public interface
void PDB_sequence_alignment::align(void)
{
  std::vector<std::string> sequences;
  std::vector<std::string> aligned_sequences;
  this->file_loader.load();
  this->_get_sequences_from_PDB(sequences);
  this->_align(sequences);
  this->_get_alignment_from_markx10_fomat(aligned_sequences);
  this->_match_residues_and_atoms(aligned_sequences);
}


// MAIN
int main (int argc, char **argv)
{
  PDB_sequence_alignment alignment;
  alignment.parse_command_line(argc, argv);
  alignment.align();

  // DEBUG
  std::cout << alignment.get_number_of_residue_matches()  << std::endl;
  std::cout << alignment.get_number_of_residue_mismatches()  << std::endl;
  std::cout << alignment.get_number_of_residue_gap_mismatches()  << std::endl;
  std::cout << alignment.get_number_of_atom_matches()  << std::endl;

  std::cout << "Residue matches" << std::endl;
  std::vector<std::pair<char, char> > residue_matches = alignment.get_residue_matches();
  for (unsigned i = 0; i < residue_matches.size(); i++)
    {
      std::cout << residue_matches[i].first << " <-> " << residue_matches[i].second << std::endl;
    } 

  std::cout << std::endl << "Atom matches" << std::endl;
  std::vector<std::pair<unsigned, unsigned> > atom_matches = alignment.get_atom_matches();
  for (unsigned i = 0; i < atom_matches.size(); i++)
    {
      std::pair<unsigned, unsigned> p = atom_matches[i];
      std::cout << p.first << " <-> " << p.second  << std::endl;
    }

  return 0;
}
