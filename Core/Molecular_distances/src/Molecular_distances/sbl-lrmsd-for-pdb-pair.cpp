//! \sbl_add_executable_to_Core{sbl-lrmsd-pdb.exe, Compute the l-RMSD distance between the first input molecule and all other ones (input are PDB files), Molecular_distances}

#include <tuple>
#include <fstream>
#include "sbl_lrmsd.hpp"
#include <SBL/Models/PDB_file_loader.hpp>
typedef SBL::Models::T_PDB_file_loader<>               File_loader;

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


// Comparator for atoms, of the is_less type,  wich, depending on the flag passed, uses:
// * 3 pieces of info: (chain id, res id, atom name)
// * 2 pieces of info: (res id, atom name)
// Nb: use chain ids to compare set of atoms belonging to several chains
class Is_less_atom_tuple{
  bool m_skip_chain_ids;
public:
  Is_less_atom_tuple(bool flag) :  m_skip_chain_ids(flag) {}
  
  bool operator()(const File_loader::Molecular_geometric_model::System::Atom *p, const File_loader::Molecular_geometric_model::System::Atom  *q)const{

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

typedef std::set<File_loader::Molecular_geometric_model::System::Atom*, Is_less_atom_tuple> Atoms_set;
  
int main(int argc, char *argv[])
{

  File_loader loader;
  int grain_mode;
  bool verbose = false;
  bool dump_xyz = false;
  bool skip_chain_ids = false;
  parse_command_line_pdb_pair(argc, argv, loader, grain_mode, verbose, dump_xyz, skip_chain_ids);
  bool reading_ok = loader.load(verbose, std::cout);  
  
  if(!reading_ok)
    return 1;

  if(loader.get_number_of_loaded_geometric_models() != 2){
      std::cerr << "Error : " << loader.get_number_of_loaded_geometric_models() << " loaded geometric model, should be 2 !" << std::endl;
      return 1;
    }

  if(loader.get_geometric_model(0).number_of_chains() != loader.get_geometric_model(1).number_of_chains()){
      std::cerr << "Error : " << loader.get_geometric_model(0).number_of_chains() << " loaded chains from the first PDb, but " << loader.get_geometric_model(1).number_of_chains() <<  " loaded chains from the second PDB !" << std::endl;
      return 1;
    }

  // First atom set : filtered from the first geometic model, depending on the grain mode
  Atoms_set atoms_1(skip_chain_ids);
  for(File_loader::Molecular_geometric_model::Atoms_iterator 
	it = loader.get_geometric_model(0).atoms_begin(); it != loader.get_geometric_model(0).atoms_end(); it++){
      switch(grain_mode)
	{
	case 0 : if(it->atom_name().compare("CA") == 0) atoms_1.insert(&*it); break;
	case 1 : if ((it->atom_name().compare("CA") == 0) ||
               (it->atom_name().compare("N") == 0) ||
               (it->atom_name().compare("C") == 0) ) atoms_1.insert(&*it); break;
	case 2 : if(it->element().compare("H") != 0) atoms_1.insert(&*it); break;
	case 3 : atoms_1.insert(&*it); break;
	default : assert(false);
	}
    }
  // Second atom set : filtered from the first geometic model, depending on the grain mode
  Atoms_set atoms_2(skip_chain_ids);
  for(File_loader::Molecular_geometric_model::Atoms_iterator 
	it = loader.get_geometric_model(1).atoms_begin(); it != loader.get_geometric_model(1).atoms_end(); it++){
      switch(grain_mode)
        {
        case 0 : if(it->atom_name().compare("CA") == 0) atoms_2.insert(&*it); break;
        case 1 : if ((it->atom_name().compare("CA") == 0) ||
                     (it->atom_name().compare("N") == 0) ||
                     (it->atom_name().compare("C") == 0) ) atoms_2.insert(&*it); break;
        case 2 : if(it->element().compare("H") != 0) atoms_2.insert(&*it); break;
        case 3 : atoms_2.insert(&*it); break;
        default : assert(false);
	}
    }

  // Intersection of atom sets
  std::vector<double> C1; // coordinates for the first subset
  std::vector<double> C2; // coordinates for the second subset
  for(Atoms_set::const_iterator it = atoms_1.begin(); it != atoms_1.end(); it++)
    {
      Atoms_set::const_iterator find = atoms_2.find(*it);
      if(find == atoms_2.end())
  	continue;
      C1.push_back((*it)->x());
      C1.push_back((*it)->y());
      C1.push_back((*it)->z());
      C2.push_back((*find)->x());
      C2.push_back((*find)->y());
      C2.push_back((*find)->z());      
    }
  if(C1.size()/3 != atoms_1.size()){
      std::cerr << "Warning : " << (atoms_1.size() - C1.size()/3) << " atoms out of " << atoms_1.size() << " have been discarded from the first PDB entry because no matching atoms have been found in the second PDB entry" << std::endl;
    }
  if(C2.size()/3 != atoms_2.size()){
      std::cerr << "Warning : " << (atoms_2.size() - C2.size()/3) << " atoms out of " << atoms_2.size() << " have been discarded from the second PDB entry because no matching atoms have been found in the first PDB entry" << std::endl;
    }
  
  if (dump_xyz){
    std::ofstream file1("file1.xyz");
    std::ofstream file2("file2.xyz");
    for(unsigned i=0; i<C1.size()/3; i++){
      file1 << boost::format("%.3f %.3f %.3f\n") % C1[3*i] % C1[3*i+1] % C1[3*i+2];
      file2 << boost::format("%.3f %.3f %.3f\n") % C2[3*i] % C2[3*i+1] % C2[3*i+2];
    }
    file1.close(); file2.close();
  }
  SBL::CSB::T_Least_RMSD_cartesian<std::vector<double> > lrmsd;
  //std::cout << lrmsd(C1, C2) << " " << C1.size()/3  << std::endl;
  std::cout << "lRMSD:" << lrmsd(C1, C2) << " #atoms:" << C1.size()/3  << std::endl;
  
  return 0;
}
