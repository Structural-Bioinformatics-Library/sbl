#ifndef SBL_MOLECULAR_DISTANCES_IS_LESS_ATOM_HPP
#define SBL_MOLECULAR_DISTANCES_IS_LESS_ATOM_HPP

#include <tuple>

//i===============================================================================
// Is_less_atoms: to compare atom representation and match atoms across 
// conformations or polypeptide chains
//i===============================================================================

// Comparator for atoms, of the is_less type,  wich, depending on the flag passed, uses:
// * 3 pieces of info: (chain id, res id, atom name)
// * 2 pieces of info: (res id, atom name)
// Nb: use chain ids to compare set of atoms belonging to several chains
template <class T_atom_type>
class Is_less_atom_tuple{
  bool m_skip_chain_ids;
  
  typedef T_atom_type Atom_type;
  
public:
  Is_less_atom_tuple(bool flag) :  m_skip_chain_ids(flag) {}

//    bool operator()(const File_loader::Molecular_geometric_model::System::Atom *p, const File_loader::Molecular_geometric_model::System::Atom  *q)const

  bool operator()(const  Atom_type*p, const Atom_type  *q)const{

    if (m_skip_chain_ids)
      return 
	std::make_tuple( p->residue_sequence_number(), p->atom_name()) <
	std::make_tuple( q->residue_sequence_number(), q->atom_name());
    else
      return 
	std::make_tuple(p->chain_identifier(), p->residue_sequence_number(), p->atom_name()) <
	std::make_tuple(q->chain_identifier(), q->residue_sequence_number(), q->atom_name());      
  }
};


/* class Is_less_atom: history of main changes.

 Class formerly used as follows:
Atoms_set atoms_1(Is_less_atom(chains_1.begin(), chains_1.end()));
Atoms_set atoms_2(Is_less_atom(chains_2.begin(), chains_2.end()));

Problem here was that recent cpp standards impose a const / bool
operator() operator, so that using
this->m_chain_map.at(p->chain_identifier()) became compulsory.

But then, consider the case of two protein conformations in 2 PDB
files, with different chains, say E and F.

Computing the intersection  of  atom sets  was raising an out_of_range exception when seeking
the atoms of chain E in the map of the second file -- and vice-versa. This was not occuring with 
this->m_chain_map[ p->chain_identifier() ] since the label was added if not present !

One option to handle this would have been to use find() before using
at(), to make sure the key was present. But the solution below which makes it possible not
to use chain ids is more flexible.


class Is_less_atom
{
public:
  std::map<char, size_t> m_chain_map;
public:
  // Map used to assign an integer to each chain in a PDB file i.e. order the chains in the PDB file
  // See the comparator < below: we first compare the chain indices
  template <class InputIterator>  Is_less_atom(InputIterator begin, InputIterator end)
  {
    for(InputIterator it = begin; it != end; it++)
      this->m_chain_map.insert(std::make_pair(*it, this->m_chain_map.size()));
  }

  // bool operator()(File_loader::Molecular_geometric_model::System::Atom *p, File_loader::Molecular_geometric_model::System::Atom*  q)const
  // {
  //   // First comparison on chain indices in case several chains are loaded in the same PDB
  //   if(this->m_chain_map[p->chain_identifier()] < this->m_chain_map[q->chain_identifier()])
  //     return true;
  //   if(this->m_chain_map[p->chain_identifier()] > this->m_chain_map[q->chain_identifier()])
  //     return false;
  //   // Second comparison: on resids
  //   if(p->residue_sequence_number() < q->residue_sequence_number())
  //     return true;
  //   if(p->residue_sequence_number() > q->residue_sequence_number())
  //     return false;
  //   // Finally: cmp on atom names
  //   return p->atom_name().compare(q->atom_name()) < 0;
  // }

  bool operator()(const File_loader::Molecular_geometric_model::System::Atom *p, const File_loader::Molecular_geometric_model::System::Atom  *q)const
  {
    // First comparison on chain indices in case several chains are loaded in the same PDB
    if(this->m_chain_map.at(p->chain_identifier()) < this->m_chain_map.at(q->chain_identifier()))
      return true;
    if(this->m_chain_map.at(p->chain_identifier()) > this->m_chain_map.at(q->chain_identifier()))
      return false;
    // Second comparison: on resids
    if(p->residue_sequence_number() < q->residue_sequence_number())
      return true;
    if(p->residue_sequence_number() > q->residue_sequence_number())
      return false;
    // Finally: cmp on atom names
    return p->atom_name().compare(q->atom_name()) < 0;
  }

};
*/

#endif
