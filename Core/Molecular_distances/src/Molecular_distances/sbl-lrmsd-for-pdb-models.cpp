//! \sbl_add_executable_to_Core{sbl-lrmsd-for-pdb-models.exe, Compute the l-RMSD distance between all the models of an input PDB, Molecular_distances}


#include <SBL/IO/Molecular_system_loader.hpp>
typedef SBL::IO::T_Molecular_system_loader<>               File_loader;


#include "sbl_lrmsd.hpp" // command line parsers
#include "sbl_molecular_distances_is_less_atom.hpp" // Is_less

// typedef std::set<File_loader::Molecular_geometric_model::System::Atom*, Is_less_atom_tuple> Atoms_set;
typedef  File_loader::Molecular_system::Atom Atom_type;
typedef std::set<Atom_type*, Is_less_atom_tuple<Atom_type> > Atoms_set;
  
typedef SBL::CSB::T_Least_RMSD_cartesian<std::vector<double> > LRMSD_vector;
  
int main(int argc, char *argv[])
{

  File_loader loader;
  LRMSD_vector lrmsd;
  int grain_mode;  
  bool skip_chain_ids = false;
  
  parse_command_line_pdb_models(argc, argv, loader, grain_mode);
  bool reading_ok = loader.load(false, std::cout);
  if(!reading_ok)
    return 1;

  if(loader.get_molecular_systems().size() != 1)
    {
      std::cerr << "Error : " << loader.get_molecular_systems().size() << " loaded geometric models, should be 1 !" << std::endl;
      return 1;
    }

  std::vector<std::vector<double> > conformations;
  
  for(std::size_t i = 1; i <= loader.get_molecular_systems()[0]->number_of_models(); i++)
    {
      std::set<char> chains;
      for(File_loader::Molecular_system::Model::Chains_iterator it = loader.get_molecular_systems()[0]->get_model(i).chains_begin(); it != loader.get_molecular_systems()[0]->get_model(i).chains_end(); it++)
	chains.insert(it->chain_identifier());
      
      // Atoms_set atoms(Is_less_atom(chains.begin(), chains.end()));
      Atoms_set atoms(skip_chain_ids);
      
      for(File_loader::Molecular_system::Model::Atoms_iterator it = loader.get_molecular_systems()[0]->get_model(i).atoms_begin(); it != loader.get_molecular_systems()[0]->get_model(i).atoms_end(); it++)
	{
	  switch(grain_mode)
	    {
	    case 0 : if(it->atom_name().compare("CA") == 0) atoms.insert(&*it); break;
	    case 1 : if ((it->atom_name().compare("CA") == 0) || (it->atom_name().compare("N") == 0) || (it->atom_name().compare("C") == 0) ) atoms.insert(&*it); break;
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
