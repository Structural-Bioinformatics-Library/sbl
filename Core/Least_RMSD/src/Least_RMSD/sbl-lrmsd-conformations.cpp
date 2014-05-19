//! \addExecutableToCore{sbl-lrmsd-conformations.exe, Compute the l-RMSD distance between the first conformation and all other ones (input is one plain txt file), Least_RMSD}

#include "sbl_lrmsd.hpp"
#include <SBL/Models/Points_d_file_loader.hpp>

typedef SBL::Models::T_Points_d_file_loader<Conformation>  File_loader;

int main(int argc, char *argv[])
{

  File_loader loader;
  parse_command_line(argc, argv, loader);
  loader.build();
  loader.statistics(std::cout);
  //  run_first_against_others(loader.get_data().begin(), loader.get_data().end());
  run_all_against_all(loader.get_data().begin(), loader.get_data().end());
  return 0;
}
