//! \sbl_add_executable_to_Core{sbl-lrmsd-for-pdb-models.exe, Compute the l-RMSD distance between all the models of an input PDB, Molecular_distances}

#include "sbl_lrmsd.hpp"
#include <SBL/Models/PDB_file_loader.hpp>

typedef SBL::Models::T_PDB_file_loader<>               File_loader;
typedef SBL::CSB::T_Least_RMSD_cartesian<std::vector<double> > LRMSD_vector;

class Is_less_atom
{
  std::map<char, size_t> m_chain_map;
public:
  
  template <class InputIterator>
  Is_less_atom(InputIterator begin, InputIterator end)
  {
    for(InputIterator it = begin; it != end; it++)
      this->m_chain_map.insert(std::make_pair(*it, this->m_chain_map.size()));
  }
/*
  bool operator()(const File_loader::Molecular_geometric_model::System::Atom* p, const File_loader::Molecular_geometric_model::System::Atom* q) const
  {
    if(this->m_chain_map[p->chain_identifier()] < this->m_chain_map[q->chain_identifier()])
      return true;
    if(this->m_chain_map[p->chain_identifier()] > this->m_chain_map[q->chain_identifier()])
      return false;
    if(p->residue_sequence_number() < q->residue_sequence_number())
      return true;
    if(p->residue_sequence_number() > q->residue_sequence_number())
      return false;
    return p->atom_name().compare(q->atom_name()) < 0;
  }
*/
  bool operator()(const File_loader::Molecular_geometric_model::System::Atom* p, const File_loader::Molecular_geometric_model::System::Atom* q) const
  {
    if(this->m_chain_map.at(p->chain_identifier()) < this->m_chain_map.at(q->chain_identifier()))
      return true;
    if(this->m_chain_map.at(p->chain_identifier()) > this->m_chain_map.at(q->chain_identifier()))
      return false;
    if(p->residue_sequence_number() < q->residue_sequence_number())
      return true;
    if(p->residue_sequence_number() > q->residue_sequence_number())
      return false;
    return p->atom_name().compare(q->atom_name()) < 0;
  }
};

typedef std::set<File_loader::Molecular_geometric_model::System::Atom*, Is_less_atom> Atoms_set;
  
int main(int argc, char *argv[])
{

  File_loader loader;
  LRMSD_vector lrmsd;
  int grain_mode;
  parse_command_line_pdb_models(argc, argv, loader, grain_mode);
  bool reading_ok = loader.load(false, std::cout);
  if(!reading_ok)
    return 1;

  if(loader.get_number_of_loaded_geometric_models() != 1)
    {
      std::cerr << "Error : " << loader.get_number_of_loaded_geometric_models() << " loaded geometric models, should be 1 !" << std::endl;
      return 1;
    }

  std::vector<std::vector<double> > conformations;
  
  for(std::size_t i = 1; i <= loader.get_number_of_models_in_loaded_PDB(0); i++)
    {
      std::set<char> chains;
      for(File_loader::Molecular_geometric_model::Chains_iterator it = loader.get_geometric_model(0, i).chains_begin(); it != loader.get_geometric_model(0, i).chains_end(); it++)
	chains.insert(it->chain_identifier());
      
      Atoms_set atoms(Is_less_atom(chains.begin(), chains.end()));
      for(File_loader::Molecular_geometric_model::Atoms_iterator it = loader.get_geometric_model(0, i).atoms_begin(); it != loader.get_geometric_model(0, i).atoms_end(); it++)
	{
	  switch(grain_mode)
	    {
	    case 0 : if(it->atom_name().compare("CA") == 0) atoms.insert(&*it); break;
	    case 1 : if ((it->atom_name().compare("CA") == 0) ||
			 (it->atom_name().compare("N") == 0) ||
			 (it->atom_name().compare("C") == 0) ) atoms.insert(&*it); break;
	    case 2 : if(it->element().compare("H") != 0) atoms.insert(&*it); break;
	    case 3 : atoms.insert(&*it); break;
	    default : assert(false);
	    }
	}

      std::vector<double> C;
      for(Atoms_set::const_iterator it = atoms.begin(); it != atoms.end(); it++)
	{
	  C.push_back((*it)->x());
	  C.push_back((*it)->y());
	  C.push_back((*it)->z());
	}
      conformations.push_back(C);
    }
  
  std::cout << "Distances between the models of the input PDB file" << std::endl;
  
  for(std::size_t i = 0; i < conformations.size(); i++)
    for(std::size_t j = i+1; j < conformations.size(); j++)
      {
	std::cout << (i+1) << " " << (j+1) << " "
		  << lrmsd(conformations[i], conformations[j])
		  << std::endl;
      }

  return 0;
}
