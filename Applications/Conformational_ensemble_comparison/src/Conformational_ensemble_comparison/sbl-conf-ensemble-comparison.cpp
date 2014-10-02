#include "Conformational_ensemble_comparison_traits.hpp"
#include <SBL/Modules/Module_manager_base.hpp>

// The manager
//i===============================================================================
// First, define the manager of this application, which uses a file
// loader for conformations in a file
class My_manager : public SBL::Modules::Module_manager_base
{

public:

  typedef SBL::Modules::Module_manager_base Base;

  // The file loader used for loading integers
  Conformations_loader        conformations_loader;

  Hausdorff_distance_module   hausdorff_distance;

  // Initialize the manager by initializing the input of the MST for NNG _module class
  My_manager() : Base("sbl-conf-ensemble-comparison")
  {
    Base::add_helper("Compare two conformational ensembles using the Hausdorff distance between the two ensembles.\nThe input consists of conformations in PDB or Point_d format.");

    //add the file loader to the manager
    Base::register_loader(conformations_loader);

    Base::register_module(hausdorff_distance, Hausdorff_distance_input(conformations_loader), 
			  "Hausdorff distance computations...", false);
  }
};//end My_manager


// Main
//i===============================================================================
int main(int argc, char *argv[])
{
  My_manager manager;
  manager.parse_command_line(argc, argv);
  manager.run_application();
  return 0;
}
