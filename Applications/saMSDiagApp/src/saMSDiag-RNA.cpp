#include "saMSDiag_traits.hpp"
#include "saMSDiag_manager.hpp"
#include "ABS-models/RNA_conformation.hpp"
#include "ABS-core/CADS/Nearest_neighbour_query_with_laesa.hpp"
#include "ABS-models/File_loader_for_rna_conformations_with_energy.hpp"
#include "saMSDiag_options_manager_for_nng_query_with_LAESA_by_k.hpp"
#include "Application_options_manager_default.hpp"
#include "saMSDiag_options_manager_for_files_rna_format.hpp"

#include "RNA_distance_wrapper.hpp"

typedef Basepair_distance                                                     Basepair_distance;
     
typedef RNA_conformation                                                      RNA_conformation; 

struct Basepair_distance{
public:

  int operator()(const RNA_conformation& p1, const RNA_conformation& p2)const{
    return bp_distance(p1.get_structure().c_str(),p2.get_structure().c_str());
  }
};

typedef T_K_nearest_neighbour_query_with_laesa
<RNA_conformation, Basepair_distance>                                         NNG_query;

typedef T_File_loader_for_rna_conformations_with_energy
<RNA_conformation> 
                                                                 File_loader;
typedef T_saMSDiag_options_manager_for_files_rna_format
<Application_options_manager_default, File_loader, RNA_conformation>                        Options_manager;


typedef T_saMSDiag_manager<saMSDiag_traits>                                   saMSDiag_manager;

int main(int argc, char *argv[])
{

  saMSDiag_manager app;
 
  app.parse_command_line(argc, argv);
  app.run_application();
  
  return EXIT_SUCCESS;
}
