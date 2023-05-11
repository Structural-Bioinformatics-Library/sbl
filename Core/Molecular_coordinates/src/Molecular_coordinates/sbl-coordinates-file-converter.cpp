//! \sbl_add_program_to_Applications{sbl-coordinates-file-converter.exe, Convert molecular geometry files such as PDB or XTC files into point-D file format, Molecular_coordinates}

#include <SBL/IO/Conformation_loader.h>

#include <SBL/Modules/Module_based_workflow.hpp>
#include <SBL/Models/Conformation_traits_vector.hpp>


typedef std::vector<double>                                    Conformation;
typedef SBL::Models::T_Conformation_traits<Conformation>       Conformation_traits;
typedef SBL::Models::T_Conformation_builder_cartesian_default<Conformation> Conformation_builder;
typedef SBL::IO::T_Conformation_loader<Conformation_builder> Conformations_loader;

int main(int argv, char** argc){

  SBL::Modules::Module_based_workflow workflow("sbl-coordinates-file-converter");
  workflow.add_helper("sbl-coordinates-file-converter is an application to convert molecular geometry files such as PDB or XTC files into point-D file format.");
  workflow.add_loader<Conformations_loader>("Conformations loader");
  workflow.parse_command_line(argv, argc);
  workflow.load();
    
  return 0;
}
