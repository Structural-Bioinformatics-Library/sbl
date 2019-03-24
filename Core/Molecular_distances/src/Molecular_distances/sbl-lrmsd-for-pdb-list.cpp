//! \sbl_add_executable_to_Core{sbl-lrmsd-pdb.exe, Compute the l-RMSD distance between the first input molecule and all other ones (input are PDB files), Molecular_distances}

#include "sbl_lrmsd.hpp"
#include <SBL/Models/Conformations_file_loader.hpp>
#include <SBL/Models/PDB_file_loader.hpp>
typedef SBL::Models::T_Conformations_file_loader<>               File_loader;
typedef SBL::Models::T_PDB_file_loader<>                         PDB_loader;

int main(int argc, char *argv[])
{

  File_loader loader;
  bool list_values;
  parse_command_line(argc, argv, loader, list_values);
  bool reading_ok = loader.load(true, std::cout);
  if(!reading_ok)
    return 1;
  
  std::vector<std::vector<double> > lrmsds;
  run_all_against_all(loader.get_geometric_model_ensemble(0).begin(), loader.get_geometric_model_ensemble(0).end(), std::back_inserter(lrmsds));
  for(unsigned i = 0; i < lrmsds.size(); i++)
    for(unsigned j = 0; j < lrmsds[i].size(); j++)
      {
	std::cout << i << " " << (i + j + 1) << " " << lrmsds[i][j] << std::endl;;
      }

  return 0;
}
