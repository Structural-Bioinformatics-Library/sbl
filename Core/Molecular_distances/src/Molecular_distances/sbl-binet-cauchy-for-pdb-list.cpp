//! \sbl_add_executable_to_Core{sbl-lrmsd-pdb.exe, Compute the l-RMSD distance between the first input molecule and all other ones (input are PDB files), Molecular_distances}

#include "sbl_binet_cauchy.hpp"
#include <SBL/Models/Conformations_file_loader.hpp>
typedef SBL::Models::T_Conformations_file_loader<>               File_loader;

int main(int argc, char *argv[])
{

  File_loader loader;
  bool list_values;
  parse_command_line(argc, argv, loader, list_values);
  bool reading_ok = loader.load(true, std::cout);
  if(!reading_ok)
    return 1;
  
  std::vector<std::vector<double> > structural_scores;
  run_all_against_all(loader.get_geometric_model_ensemble(0).begin(), loader.get_geometric_model_ensemble(0).end(), std::back_inserter(structural_scores));
  for(unsigned i = 0; i < structural_scores.size(); i++)
    for(unsigned j = 0; j < structural_scores[i].size(); j++)
      {
        std::cout << i << " " << (i + j + 1) << " " << structural_scores[i][j] << std::endl;;
      }

  return 0;
}
