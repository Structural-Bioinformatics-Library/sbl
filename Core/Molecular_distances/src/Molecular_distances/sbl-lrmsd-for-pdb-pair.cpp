//! \sbl_add_executable_to_Core{sbl-lrmsd-pdb.exe, Compute the l-RMSD distance between the first input molecule and all other ones (input are PDB files), Molecular_distances}

#include "sbl_lrmsd.hpp"
#include <SBL/Models/PDB_file_loader.hpp>
typedef SBL::Models::T_PDB_file_loader<>               File_loader;

int main(int argc, char *argv[])
{

  File_loader loader;
  bool list_values;
  parse_command_line(argc, argv, loader, list_values);
  bool reading_ok = loader.load(true, std::cout);
  if(!reading_ok)
    return 1;

  if(loader.get_number_of_loaded_geometric_models() != 2)
    {
      std::cerr << "Error : " << loader.get_number_of_loaded_geometric_models() << " loaded geometric model, should be 2 !" << std::endl;
      return 1;
    }

  std::vector<double> C1;
  std::vector<double> C2;
  for(File_loader::Molecular_geometric_model::Atoms_iterator it = loader.get_geometric_model(0).atoms_begin(); it != loader.get_geometric_model(0).atoms_end(); it++)
    {
      C1.push_back(it->x());
      C1.push_back(it->y());
      C1.push_back(it->z());
    }
  for(File_loader::Molecular_geometric_model::Atoms_iterator it = loader.get_geometric_model(1).atoms_begin(); it != loader.get_geometric_model(1).atoms_end(); it++)
    {
      C2.push_back(it->x());
      C2.push_back(it->y());
      C2.push_back(it->z());
    }
  
  SBL::CSB::T_Least_RMSD_cartesian<std::vector<double> > lrmsd;
  std::cout << lrmsd(C1, C2) << std::endl;

  return 0;
}
