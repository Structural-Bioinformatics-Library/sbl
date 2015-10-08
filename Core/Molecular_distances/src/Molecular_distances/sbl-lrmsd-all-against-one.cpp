//! \sbl_add_program_to_Core{sbl-lrmsd-all-against-one.exe, Compute the l-RMSD distance between the first conformation and all other ones (input is one plain txt file), Molecular_distances}

#include "sbl_lrmsd.hpp"
#include <SBL/Models/Points_d_file_loader.hpp>

typedef SBL::Models::T_Points_d_file_loader<Conformation>  Molecular_geometry_loader;

int main(int argc, char *argv[])
{

  Molecular_geometry_loader loader;
  bool list_values = true;
  bool save_registered_conformations = false;
  parse_command_line(argc, argv, loader, list_values, save_registered_conformations);
  loader.load(true, std::cout);
  //  loader.statistics(std::cout);
  if(loader.get_number_of_loaded_geometric_model_ensembles() == 1)
    run_first_against_others(*loader.get_geometric_model_ensemble().begin(), ++loader.get_geometric_model_ensemble().begin(), loader.get_geometric_model_ensemble().end(), list_values, save_registered_conformations);
  else
    run_first_against_others(*loader.get_geometric_model_ensemble(0).begin(), loader.get_geometric_model_ensemble(1).begin(), loader.get_geometric_model_ensemble(1).end(), list_values, save_registered_conformations);
    
  if(loader.get_number_of_loaded_geometric_model_ensembles() == 1)
    compute_bounding_box(loader.get_geometric_model_ensemble().begin(), loader.get_geometric_model_ensemble().end());
  else
    compute_bounding_box(loader.get_geometric_model_ensemble(1).begin(), loader.get_geometric_model_ensemble(1).end());
    
  return 0;
}
