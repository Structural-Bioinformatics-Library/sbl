//! \sbl_add_executable_to_Core{sbl-lrmsd-pdb.exe, Compute the l-RMSD distance between the first input molecule and all other ones (input are PDB files), Molecular_distances}

#include <fstream>

#include <boost/format.hpp>

#include <SBL/IO/Molecular_system_loader.hpp>
typedef SBL::IO::T_Molecular_system_loader<>               File_loader;

#include "sbl_lrmsd.hpp" // command line parsers
#include "sbl_molecular_distances_is_less_atom.hpp" // Is_less

// typedef std::set<File_loader::Molecular_geometric_model::System::Atom*, Is_less_atom_tuple> Atoms_set;
typedef  File_loader::Molecular_system::Atom Atom_type;
typedef std::set<Atom_type*, Is_less_atom_tuple<Atom_type> > Atoms_set;
  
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

  if(loader.get_molecular_systems().size() != 2){
      std::cerr << "Error : " << loader.get_molecular_systems().size() << " loaded geometric model, should be 2 !" << std::endl;
      return 1;
    }

  if(loader.get_molecular_systems()[0]->get_model(1).number_of_chains() != loader.get_molecular_systems()[1]->get_model(1).number_of_chains()){
      std::cerr << "Error : " << loader.get_molecular_systems()[0]->get_model(1).number_of_chains() << " loaded chains from the first PDb, but " << loader.get_molecular_systems()[1]->get_model(1).number_of_chains() <<  " loaded chains from the second PDB !" << std::endl;
      return 1;
    }

  // First atom set : filtered from the first geometic model, depending on the grain mode
  Atoms_set atoms_1(skip_chain_ids);
  for(File_loader::Molecular_system::Model::Atoms_iterator
	it = loader.get_molecular_systems()[0]->get_model(1).atoms_begin(); it != loader.get_molecular_systems()[0]->get_model(1).atoms_end(); it++){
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
  for(File_loader::Molecular_system::Model::Atoms_iterator
	it = loader.get_molecular_systems()[1]->get_model(1).atoms_begin(); it != loader.get_molecular_systems()[1]->get_model(1).atoms_end(); it++){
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
