//! \sbl_add_executable_to_Core{sbl-lrmsd-all-against-one.exe, Compute the l-RMSD distance between the first conformation and all other ones (input is one plain txt file), Molecular_distances}

#include "sbl_lrmsd.hpp"
#include <SBL/Models/Points_d_file_loader.hpp>

typedef SBL::Models::T_Points_d_file_loader<Conformation>  Molecular_geometry_loader;

int main(int argc, char *argv[])
{

  Molecular_geometry_loader loader;
  bool list_values = true;
  parse_command_line(argc, argv, loader, list_values);
  loader.load();
  loader.statistics(std::cout);
  run_first_against_others(loader.get_data().begin(), loader.get_data().end(), list_values);
  compute_bounding_box(loader.get_data().begin(), loader.get_data().end());
    
  //possibility to load from 2 files

  //add stats on (min, max, med, mean) of lrmsd

  //return registered conformations: option -r (new file __registered)

  return 0;
}
