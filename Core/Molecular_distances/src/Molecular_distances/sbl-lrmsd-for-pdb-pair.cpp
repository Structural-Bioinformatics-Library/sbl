//! \sbl_add_executable_to_Core{sbl-lrmsd-pdb.exe, Compute the l-RMSD distance between the first input molecule and all other ones (input are PDB files), Molecular_distances}

#include <fstream>
#include "sbl_lrmsd.hpp"
#include <SBL/Models/PDB_file_loader.hpp>
typedef SBL::Models::T_PDB_file_loader<>               File_loader;

class Is_less_atom
{
  std::map<char, size_t> m_chain_map;
public:
  // Map used to assign an integer to each chain in a PDB file i.e. order the chains in the PDB file
  // See the comparator < below: we first compare the chain indices
  template <class InputIterator>  Is_less_atom(InputIterator begin, InputIterator end)
  {
    for(InputIterator it = begin; it != end; it++)
      this->m_chain_map.insert(std::make_pair(*it, this->m_chain_map.size()));
  }
/*
  bool operator()(File_loader::Molecular_geometric_model::System::Atom *p, File_loader::Molecular_geometric_model::System::Atom*  q)const
  {
    // First comparison on chain indices in case several chains are loaded in the same PDB
    if(this->m_chain_map[p->chain_identifier()] < this->m_chain_map[q->chain_identifier()])
      return true;
    if(this->m_chain_map[p->chain_identifier()] > this->m_chain_map[q->chain_identifier()])
      return false;
    // Second comparison: on resids
    if(p->residue_sequence_number() < q->residue_sequence_number())
      return true;
    if(p->residue_sequence_number() > q->residue_sequence_number())
      return false;
    // Finally: cmp on atom names
    return p->atom_name().compare(q->atom_name()) < 0;
  }
*/

  bool operator()(const File_loader::Molecular_geometric_model::System::Atom *p, const File_loader::Molecular_geometric_model::System::Atom  *q)const
  {
    // First comparison on chain indices in case several chains are loaded in the same PDB
    if(this->m_chain_map.at(p->chain_identifier()) < this->m_chain_map.at(q->chain_identifier()))
      return true;
    if(this->m_chain_map.at(p->chain_identifier()) > this->m_chain_map.at(q->chain_identifier()))
      return false;
    // Second comparison: on resids
    if((*p).residue_sequence_number() < (*q).residue_sequence_number())
      return true;
    if((*p).residue_sequence_number() > (*q).residue_sequence_number())
      return false;
    // Finally: cmp on atom names
    return (*p).atom_name().compare((*q).atom_name()) < 0;
  }
};

typedef std::set<File_loader::Molecular_geometric_model::System::Atom*, Is_less_atom> Atoms_set;
  
int main(int argc, char *argv[])
{

  File_loader loader;
  int grain_mode;
  bool verbose = false;
  bool dump_xyz = false;
  parse_command_line_pdb_pair(argc, argv, loader, grain_mode, verbose, dump_xyz);
  bool reading_ok = loader.load(verbose, std::cout);  
  
  if(!reading_ok)
    return 1;

  if(loader.get_number_of_loaded_geometric_models() != 2)
    {
      std::cerr << "Error : " << loader.get_number_of_loaded_geometric_models() << " loaded geometric model, should be 2 !" << std::endl;
      return 1;
    }

  if(loader.get_geometric_model(0).number_of_chains() != loader.get_geometric_model(1).number_of_chains())
    {
      std::cerr << "Error : " << loader.get_geometric_model(0).number_of_chains() << " loaded chains from the first PDb, but " << loader.get_geometric_model(1).number_of_chains() <<  " loaded chains from the second PDB !" << std::endl;
      return 1;
    }

  std::set<char> chains_1;
  std::set<char> chains_2;
  for(File_loader::Molecular_geometric_model::Chains_iterator it = loader.get_geometric_model(0).chains_begin(); it != loader.get_geometric_model(0).chains_end(); it++)
    chains_1.insert(it->chain_identifier());
  for(File_loader::Molecular_geometric_model::Chains_iterator it = loader.get_geometric_model(1).chains_begin(); it != loader.get_geometric_model(1).chains_end(); it++)
    chains_2.insert(it->chain_identifier());
  
  Atoms_set atoms_1(Is_less_atom(chains_1.begin(), chains_1.end()));
  Atoms_set atoms_2(Is_less_atom(chains_2.begin(), chains_2.end()));
  for(File_loader::Molecular_geometric_model::Atoms_iterator it = loader.get_geometric_model(0).atoms_begin(); it != loader.get_geometric_model(0).atoms_end(); it++)
    {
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
  for(File_loader::Molecular_geometric_model::Atoms_iterator it = loader.get_geometric_model(1).atoms_begin(); it != loader.get_geometric_model(1).atoms_end(); it++)
    {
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
  std::vector<double> C1;
  std::vector<double> C2;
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
