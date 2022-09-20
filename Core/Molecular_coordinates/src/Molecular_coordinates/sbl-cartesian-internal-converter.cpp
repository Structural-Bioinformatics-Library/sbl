//! \sbl_add_program_to_Applications{sbl-cartesian-internal-converter.exe, Create, Molecular_coordinates}

#include <SBL/Modules/Module_based_workflow.hpp>
#include <SBL/CSB/Internal_cartesian_coordinates_file_converter.hpp>

typedef std::vector<double>                                    Conformation;
typedef SBL::CSB::Internal_cartesian_file_converter IC_CC_converter;

int main(int argv, char** argc){

  SBL::Modules::Module_based_workflow workflow("sbl-cartesian-internal-converter");
  workflow.add_helper("sbl-cartesian-internal-converter Ouput Internal coordinates individual files from pdb files and vice versa.");
  workflow.add_loader<IC_CC_converter>("Internal  Cartesian Coordinates converter");
  workflow.parse_command_line(argv, argc);
  workflow.load();

  return 0;
}
