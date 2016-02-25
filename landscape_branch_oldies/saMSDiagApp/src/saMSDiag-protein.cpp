#include "saMSDiag_traits.hpp"
#include "saMSDiag_manager.hpp"
#include "Command_line_options_for_grid_points.hpp"
#include "ABS-models/Protein_conformation.hpp"
#include "ABS-core/CADS/Nearest_neighbour_query_with_laesa.hpp"
#include "ABS-models/File_loader_for_protein_conformations_with_energy.hpp"

#include<CGAL/Cartesian_d.h>

typedef CGAL::Cartesian_d<double>                                             Kernel_d;
     
typedef T_Protein_conformation<Kernel_d>                                      Protein_conformation; 

typedef T_Nearest_neighbour_query_with_laesa
<Protein_conformation, L_rmsd>                                                NNG_query;

typedef T_File_loader_for_protein_conformations_with_energy
< Protein_conformation>                                                       File_loader;
typedef T_saMSDiag_traits<Protein_conformation, L_rmsd, NNG_query,
			  Command_line_options_for_grid_points, File_loader>  saMSDiag_traits;

typedef T_saMSDiag_manager<saMSDiag_traits>                                   saMSDiag_manager;

int main(int argc, char *argv[])
{

  saMSDiag_manager app;
 
  app.parse_command_line(argc, argv);
  app.run_application();
  
  return EXIT_SUCCESS;
}
