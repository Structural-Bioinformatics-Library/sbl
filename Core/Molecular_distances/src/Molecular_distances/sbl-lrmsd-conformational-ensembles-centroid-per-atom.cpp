//! \sbl_add_executable_to_Core{sbl-lrmsd-conformational-ensembles-centroid-per-atom.exe, Compute the centroid of the input list of conformations (input is one plain txt file), Molecular_distances}

#include "sbl_lrmsd.hpp"
#include <SBL/Models/Points_d_file_loader.hpp>

typedef SBL::Models::T_Points_d_file_loader<Conformation>  Molecular_geometric_model_loader;

int main(int argc, char *argv[])
{

  Molecular_geometric_model_loader loader;
  bool list_values = true;
  parse_command_line(argc, argv, loader, list_values);
  loader.load(true, std::cout);
  Conformation centroid = compute_centroid_per_atom_with_registration(loader.get_data().begin(), loader.get_data().end());
  //  Conformation centroid = compute_centroid_per_atom_without_registration(loader.get_data().begin(), loader.get_data().end());
  std::cout << centroid << std::endl;
  return 0;
}
