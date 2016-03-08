// file PDB_residues_and_atoms_matching.hpp

#ifndef _PDB_RESIDUES_AND_ATOMS_MATCHING_HPP_
#define _PDB_RESIDUES_AND_ATOMS_MATCHING_HPP_

#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <cstdlib>
#include <cassert>
#include <map>
#include <boost/assign/list_of.hpp>

template <typename Molecular_system>
class PDB_residues_and_atoms_matching{

// private:
//   typedef typename ESBTL::Molecular_system<ESBTL::Default_system_items,
// 					   CGAL::Point_3<CGAL::Filtered_kernel<ESBTL::CGAL::Kernel_with_atom<double> > > > Molecular_system;

private:
  struct less_than_atom_name
  {
    inline bool operator() (const typename Molecular_system::Residue::Atoms_iterator e1,
			    const typename Molecular_system::Residue::Atoms_iterator e2)
    {
      return (e1->atom_name() < e2->atom_name());
    }
  };

private:
  std::string outdir_and_prefix;

  typename  Molecular_system::Chain chain1, chain2;
  
  // how to represent gaps in the containers
  char gap_symbol;

  // amino acid one-letter representation
  std::vector<std::pair<char, char> > residue_matches;
  std::vector<std::pair<std::string, std::string> >  residue_seq_pos_matches;  
  std::vector<std::pair<char, char> > residue_mismatches;
  std::vector<std::pair<char, char> > residue_gap_mismatches;
  
  // atom serial number
  std::vector<std::pair<unsigned, unsigned> > atom_matches;

  // amino-acid three letters code to one letter code
  const static std::map<std::string, char> _t_to_o;
  
  bool verbose;

private:
  void _match_residues_and_atoms(std::pair<std::string, std::string> &aligned_sequences);
  void _match_atoms_serial_numbers(typename Molecular_system::Chain::Residues_iterator it1,
				   typename Molecular_system::Chain::Residues_iterator it2);
  
public:

  PDB_residues_and_atoms_matching(typename Molecular_system::Chain c1,
				  typename Molecular_system::Chain c2,
				  bool verbose_ = false):
    chain1(c1),
    chain2(c2),
    outdir_and_prefix(""),
    gap_symbol('-'),
    residue_matches(std::vector<std::pair<char, char> >()),
    residue_seq_pos_matches(std::vector<std::pair<std::string, std::string> >()), 
    residue_mismatches(std::vector<std::pair<char, char> >()),
    residue_gap_mismatches(std::vector<std::pair<char, char> >()),
    atom_matches(std::vector<std::pair<unsigned, unsigned> >()),
    verbose(verbose_)
  {}
  
  static char three_letters_to_one_letter_aa_code(std::string &tlc);
  double get_match_proportion(void);
  void write_atom_matchings(void);
  void write_residue_matchings(void);

  // accessors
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

// public interface

template <typename Molecular_system>
void
PDB_residues_and_atoms_matching<Molecular_system>::write_atom_matchings(void)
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

template <typename Molecular_system>
void
PDB_residues_and_atoms_matching<Molecular_system>::write_residue_matchings(void)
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

template <typename Molecular_system>
double
PDB_residues_and_atoms_matching<Molecular_system>::get_match_proportion(void)
{
  unsigned match = this->residue_matches.size();
  unsigned mismatch = this->residue_mismatches.size();
  unsigned gmismatch = this->residue_gap_mismatches.size();
  unsigned total = match + mismatch + gmismatch;
  return static_cast<double>(match) / total;
}

// internals

template <typename Molecular_system>
const std::map<std::string, char>
PDB_residues_and_atoms_matching<Molecular_system>::_t_to_o = 
				 boost::assign::map_list_of("ALA",'A') ("CYS",'C') ("ASP",'D') 
				 ("GLU",'E') ("PHE",'F') ("GLY",'G') ("HIS",'H') ("ILE",'I') 
				 ("LYS",'K') ("LEU",'L') ("MET",'M') ("ASN",'N') ("PRO",'P') 
				 ("GLN",'Q') ("ARG",'R') ("SER",'S') ("THR",'T') ("VAL",'V') 
				 ("TRP",'W') ("TYR",'Y');

template <typename Molecular_system>
char 
PDB_residues_and_atoms_matching<Molecular_system>::three_letters_to_one_letter_aa_code(std::string &tlc)
{
  std::map<std::string, char>::const_iterator it = PDB_residues_and_atoms_matching<Molecular_system>::_t_to_o.find(tlc);
  if (it == PDB_residues_and_atoms_matching<Molecular_system>::_t_to_o.end())
    {
      std::cerr << "Three_letters_to_one_letter_aa_code::operator() Error: Unknown residue: " 
		<< tlc << std::endl;
      std::exit(EXIT_FAILURE);
    }
  return it->second;
}  

// return the atom serial number of matching atoms in residues.  This
// assumes both residues are the same. One cannot match the atoms in a
// Gly with those in a Trp.
template <typename Molecular_system>
void 
PDB_residues_and_atoms_matching<Molecular_system>::_match_atoms_serial_numbers(typename Molecular_system::Chain::Residues_iterator rit1,
									       typename Molecular_system::Chain::Residues_iterator rit2)
{
  assert(rit1->residue_name() == rit2->residue_name());

  if (rit1->number_of_atoms() != rit2->number_of_atoms())
    {
      if(this->verbose)
	{
	  std::cerr << "WARNING: Number of atoms mismatch between residues " 
		    << rit1->residue_sequence_number() << " and " 
		    << rit2->residue_sequence_number() << " (" 
		    << this->three_letters_to_one_letter_aa_code(rit1->residue_name()) << " and " 
		    << this->three_letters_to_one_letter_aa_code(rit2->residue_name())
		    << "): " <<  rit1->number_of_atoms() << " != "
		    << rit2->number_of_atoms() << std::endl;
	}
      return;
    }
  typename Molecular_system::Residue::Atoms_iterator ait1 = rit1->atoms_begin();
  typename Molecular_system::Residue::Atoms_iterator ait2 = rit2->atoms_begin();
  // If the atoms are numbered differently, we have to sort them by
  // name first and match them afterwards.
  // E.g.:
  // File 1:
  // ATOM     23  CD  PRO E   4      10.720 -15.117  19.226  1.00 20.90           C
  // ATOM     24  CG  PRO E   4      11.946 -14.499  18.577  1.00 33.19           C
  // File 2:
  // ATOM     23  CG  PRO E   4      11.946 -14.499  18.577  1.00 33.19           C  
  // ATOM     24  CD  PRO E   4      10.720 -15.117  19.226  1.00 20.90           C 
  std::vector<typename Molecular_system::Residue::Atoms_iterator> to_be_ordered1;
  std::vector<typename Molecular_system::Residue::Atoms_iterator> to_be_ordered2;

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

template <typename Molecular_system>
void 
PDB_residues_and_atoms_matching<Molecular_system>::_match_residues_and_atoms(std::pair<std::string, std::string> &aligned_sequences)
{
  assert(aligned_sequences.first.size() == aligned_sequences.second.size());

  typename Molecular_system::Chain::Residues_iterator rit1 = this->chain1.residues_begin();
  typename Molecular_system::Chain::Residues_iterator rit2 = this->chain2.residues_begin();

  for (unsigned i = 0; i < aligned_sequences.first.size(); i++)
    {
      // residue match: match the atoms, go to next residue in the PDB
      if (aligned_sequences.first[i] == aligned_sequences.second[i])
	{
	  assert(rit1 != this->chain1.residues_end());
	  assert(rit2 != this->chain2.residues_end());
	  this->residue_matches.push_back(std::make_pair(this->three_letters_to_one_letter_aa_code(rit1->residue_name()), 
							 this->three_letters_to_one_letter_aa_code(rit2->residue_name())));
	  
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
	  
	  this->residue_seq_pos_matches.push_back(std::make_pair(position1, 
								 position2));
	  this->_match_atoms_serial_numbers(rit1, rit2);
	  ++rit1;
	  ++rit2;
	}
      // gap in sequence 0: only move to the next residue in the PBD of sequence 1
      else if (aligned_sequences.first[i] == this->gap_symbol)
	{
	  assert(rit2 != this->chain2.residues_end());
	  this->residue_gap_mismatches.push_back(std::make_pair(this->gap_symbol, 
								this->three_letters_to_one_letter_aa_code(rit2->residue_name())));
	  ++rit2;
	}
      // gap in sequence 1: only move to the next residue in the PBD of sequence 0
      else if (aligned_sequences.second[i] == this->gap_symbol)
	{
	  assert(rit1 != this->chain1.residues_end());
	  this->residue_gap_mismatches.push_back(std::make_pair(this->three_letters_to_one_letter_aa_code(rit1->residue_name()), 
								this->gap_symbol));
	  ++rit1;
	}
      // mismatch: go to next residue in the PDB
      else
	{
	  assert(rit1 != this->chain1.residues_end());
	  assert(rit2 != this->chain2.residues_end());
	  // record the mismatch
	  this->residue_mismatches.push_back(std::make_pair(this->three_letters_to_one_letter_aa_code(rit1->residue_name()), 
							    this->three_letters_to_one_letter_aa_code(rit2->residue_name())));
	  // DEBUG
	  //std::cout << (*rit1).residue_name()
	  //<< (*rit2).residue_name() << std::endl;
	  ++rit1;
	  ++rit2;
	}	 
    }
}

#endif // _PDB_RESIDUES_AND_ATOMS_MATCHING_HPP_

