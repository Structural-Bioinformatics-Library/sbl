#include "saMSDiag_traits.hpp"
#include "saMSDiag_manager.hpp"
#include "ABS-models/RNA_conformation.hpp"
#include "ABS-core/CADS/Nearest_neighbour_query_with_LAESA.hpp"
#include "ABS-models/File_loader_for_rna_conformations_with_energy.hpp"
#include "saMSDiag_options_manager_for_nng_query_with_LAESA_by_range.hpp"
#include "Application_options_manager_default.hpp"
#include "saMSDiag_options_manager_for_one_input_file.hpp"

#include "ABS-models/RNA_distance_wrapper.hpp"

     
typedef RNA_conformation                                                      RNA_conformation; 

struct Basepair_distance{

public:
  typedef int    FT;

  int operator()(const RNA_conformation& p1, const RNA_conformation& p2)const{
    return bp_distance(p1.get_structure().c_str(),p2.get_structure().c_str());
  }
};

typedef CADS::T_R_nearest_neighbour_query_with_LAESA
<RNA_conformation, Basepair_distance>                                         NNG_query;

typedef T_File_loader_for_rna_conformations_with_energy
<RNA_conformation> 
                                                                 File_loader;

typedef T_saMSDiag_options_manager_for_one_input_file
<Application_options_manager_default, File_loader>                        Options_manager_base;
typedef T_saMSDiag_options_manager_for_nng_query_with_LAESA_by_range
<NNG_query, Options_manager_base>                            Options_manager;



typedef T_saMSDiag_traits<RNA_conformation, Basepair_distance,
			  Options_manager>  saMSDiag_traits;

typedef T_saMSDiag_manager<saMSDiag_traits>                                   saMSDiag_manager;

int main(int argc, char *argv[])
{

  saMSDiag_manager app;
 
  app.parse_command_line(argc, argv);
  app.run_application();
  
  return EXIT_SUCCESS;
}
