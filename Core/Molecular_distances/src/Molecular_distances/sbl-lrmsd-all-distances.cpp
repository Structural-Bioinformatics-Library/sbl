//! \sbl_add_executable_to_Core{sbl-lrmsd-conformations.exe, Compute the l-RMSD distance between the first conformation and all other ones (input is one plain txt file), Molecular_distances}

#include "sbl_lrmsd.hpp"
#include <SBL/Models/Points_d_file_loader.hpp>

typedef SBL::Models::T_Points_d_file_loader<Conformation>  Molecular_geometric_model_loader;

int main(int argc, char *argv[])
{

  Molecular_geometric_model_loader loader;
  bool list_values = true;
  parse_command_line(argc, argv, loader, list_values);
  loader.load();
  loader.statistics(std::cout);
  std::ofstream out("all_distances.txt");
  std::vector<std::vector<double> > lrmsds;
  run_all_against_all(loader.get_data().begin(), loader.get_data().end(), std::back_inserter(lrmsds));
     
  for(unsigned i = 0; i < lrmsds.size(); i++)
    for(unsigned j = 0; j < lrmsds[i].size(); j++)
      out << i << " " << (i + j + 1) << " " << lrmsds[i][j] << std::endl;

  out.close();
  return 0;
}
