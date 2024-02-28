//! \sbl_add_program_to_Applications{sbl-energy-BLN.exe, Computes the potential energy of a list of conformations using the BLN force field, Molecular_potential_energy}

#include <iostream>

#include <SBL/IO/PathFileToPaths.h>

#include "Force_field_coarse_BLN.hpp"

struct Options
{
  bool help;

  std::string confpoints_fn;
  std::string confpdb_fn;
  std::string ff_parameters_fn;
  double      non_bonded_threshold;
  bool        verbose;
  bool        dimensionless;
  
  inline Options(void)
    : help(false),
      confpoints_fn(""),
      confpdb_fn(""),
      ff_parameters_fn(""),
      non_bonded_threshold(-1),
      verbose(false),
      dimensionless(false)
  {
  }
};


void parse_command_line(int argc, char *argv[], Options& options)
{
  boost::program_options::options_description description("Options");

  description.add_options()
    ("help,h", boost::program_options::bool_switch(&options.help)->implicit_value(true)->default_value(false), "Print this help message")
    ("conf-from-pdbs,c", boost::program_options::value<std::string>(&options.confpdb_fn), "File listing conformations as PDB files")
    ("conf-from-points,C", boost::program_options::value<std::string>(&options.confpoints_fn), "File listing conformations as D points")
    ("ff", boost::program_options::value<std::string>(&options.ff_parameters_fn), "FFXML file for the force fields parameters")
    ("non-bonded-threshold,t", boost::program_options::value<double>(&options.non_bonded_threshold), "Threshold over non-bonded distances (non positive is ignored)")
    ("verbose,v", boost::program_options::bool_switch(&options.verbose)->implicit_value(true)->default_value(false), "Toggle to verbose mode")
    ("dimensionless,d", boost::program_options::bool_switch(&options.dimensionless)->implicit_value(true)->default_value(false), "Remove the unit from the output values");
  
  boost::program_options::variables_map vm; 
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);

  if(options.help)
    {
      std::cout << description << std::endl;
      exit(EXIT_SUCCESS);
    }
}



int main(int argv, char** argc){
  
  Options options;
  parse_command_line(argv, argc, options);
  
  Conformations_loader conformation_loader;
  Conformations_loader::Molecular_system_loader& ms_conformation_loader = conformation_loader.get_molecular_system_loader();
  Potential_energy_parameters_loader parameters_loader;

  //Conformations
  if(options.confpdb_fn != "") {
    ms_conformation_loader.set_loaded_file_paths(SBL::IO::path_file_to_paths(options.confpdb_fn));
  }
  ms_conformation_loader.set_loaded_hydrogens(true);
  if(options.confpoints_fn != "") {
    conformation_loader.set_point_file_names({options.confpoints_fn});
  }

  //Force field
  parameters_loader.set_file_name(options.ff_parameters_fn);
  parameters_loader.set_is_degree(false);
  parameters_loader.set_is_nanometer(false);
  parameters_loader.set_is_kilojoule(false);
  
  if(options.verbose) {
    std::cout << "Loading conformations..." << std::endl;
  }
  conformation_loader.load(options.verbose, std::cout);
  if(options.verbose) {
    std::cout << "Loading force field parameters..." << std::endl;
  }
  parameters_loader.load(options.verbose);

  Covalent_structure S;
  Covalent_structure_builder()(S);
    
  Molecular_potential_energy comp;
  //Use only the first system
  for(unsigned i = 0; i <  conformation_loader.get_conformations()[0].size(); ++i) {
      Molar_energy energy =  comp(conformation_loader.get_conformations()[0][i], S);
      if(options.dimensionless) {
        std::cout << Unit_system_traits::value(energy) << std::endl;
      } else {
        std::cout << energy << std::endl;
      }
  }
    
    return 0;
}
