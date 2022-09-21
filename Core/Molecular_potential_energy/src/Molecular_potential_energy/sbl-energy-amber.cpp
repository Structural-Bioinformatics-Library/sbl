//! \sbl_add_program_to_Applications{sbl-energy-amber.exe, Computes the potential energy of a list of conformations using the Amber force field, Molecular_potential_energy}

// sbl-energy-amber.exe -c list-file-conformations.txt -s sequence-file.pdb -p charmm36.xml

#include <iostream>
#include "Force_field_atomic_amber.hpp"

struct Options
{
  bool help;


  std::string confpoints_fn;
  std::string confpdb_fn;
  std::string structure_fn;
  std::string parameters_fn;
  double      non_bonded_threshold;
  bool        verbose;
  bool        dimensionless;
  bool        load_water;
  bool        dump_energy_terms;

  inline Options(void)
    : help(false),
      confpoints_fn(""),
      confpdb_fn(""),
      structure_fn(""),
      parameters_fn(""),
      non_bonded_threshold(-1),
      verbose(false),
      dimensionless(false),
      load_water(false),
      dump_energy_terms(false)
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
    ("structure,s", boost::program_options::value<std::string>(&options.structure_fn), "PDB file for the covalent structure of the molecule")
    ("parameters,p", boost::program_options::value<std::string>(&options.parameters_fn), "FFXML file for the force fields parameters")
    ("non-bonded-threshold,t", boost::program_options::value<double>(&options.non_bonded_threshold), "Threshold over non-bonded distances (non positive is ignored)")
    ("verbose,v", boost::program_options::bool_switch(&options.verbose)->implicit_value(true)->default_value(false), "Toggle to verbose mode")
    ("dimensionless,d", boost::program_options::bool_switch(&options.dimensionless)->implicit_value(true)->default_value(false), "Remove the unit from the output values")
    ("with-water,w", boost::program_options::bool_switch(&options.load_water)->implicit_value(true)->default_value(false), "Load water molecules")
    ("energy-terms", boost::program_options::bool_switch(&options.dump_energy_terms)->implicit_value(true)->default_value(false), "Dump individual energy terms");
  
  boost::program_options::variables_map vm; 
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);
  
  Lennard_Jones_term::s_dump_flag = options.dump_energy_terms;
  Lennard_Jones_term::s_ofname = "/tmp/LJ-terms.txt";
  Lennard_Jones_term::s_ostream;

  if(options.help)
    {
      std::cout << description << std::endl;
      exit(EXIT_SUCCESS);
    }
}



int main(int argv, char** argc){
  
  Options options;
  parse_command_line(argv, argc, options);
  
  Covalent_structure_loader structure_loader;
  Conformations_loader conformation_loader;
  Potential_energy_parameters_loader parameters_loader;
  
  structure_loader.add_input_file_name(options.structure_fn);
  if(options.confpdb_fn.compare("") != 0)
    conformation_loader.add_input_pdb_file_name(options.confpdb_fn);
  if(options.confpoints_fn.compare("") != 0)
    conformation_loader.add_input_points_file_name(options.confpoints_fn);
  structure_loader.set_loaded_water(options.load_water); 
  conformation_loader.set_loaded_water(options.load_water);
  parameters_loader.set_file_name(options.parameters_fn);
  if(options.non_bonded_threshold > 0)
    Non_bonded_visitor::set_threshold(options.non_bonded_threshold);
  
  structure_loader.set_coarse_level(0);    
  conformation_loader.set_loaded_hydrogen(true);
  parameters_loader.set_is_nanometer(true);//Amber metric scale in nanometer
  parameters_loader.set_is_degree(false);//Amber angles in radian
  parameters_loader.set_is_kilojoule(true);//Amber constants are for joule, not calories
  parameters_loader.set_is_coulomb(true);
  parameters_loader.set_ignore_1_3_interactions(true);

  if(options.verbose)
    std::cout << "Loading conformations..." << std::endl;
  conformation_loader.load(options.verbose, std::cout);
  if(options.verbose)
    std::cout << "Loading force field parameters..." << std::endl;
  parameters_loader.load(options.verbose);
  if(options.verbose)
    std::cout << "Loading covalent structure..." << std::endl;
  structure_loader.load(options.verbose, std::cout);
    
  Covalent_structure S;
  Build_structure_parameters()(structure_loader.get_covalent_structure(0), S);

  Non_bonded_contributions bonded_funct;
  Bonded_contributions nbonded_funct;
  Molecular_potential_energy tot_funct;
  LJ_contributions lj_funct;

  for(unsigned i = 0; i <  conformation_loader.get_geometric_model_ensemble().size(); i++)
    {
      Molar_energy tot_ene;
      tot_ene = tot_funct(conformation_loader.get_geometric_model_ensemble()[i], S);

      Molar_energy bonded_ene;
      // bonded_ene =  bonded_funct(conformation_loader.get_geometric_model_ensemble()[i], S);
      
      Molar_energy nbonded_ene;
      // nbonded_ene = nbonded_funct(conformation_loader.get_geometric_model_ensemble()[i], S);
      
      Molar_energy lj_ene;
      // jl_ene = lj_funct(conformation_loader.get_geometric_model_ensemble()[i], S);
      
      // std::cout << "Dumping bonded/non-bonded/total/LJ energies\n";
      if(options.dimensionless){
	std::cout << Unit_system_traits::value(tot_ene) << std::endl;
	// std::cout << Unit_system_traits::value(bonded_ene) << std::endl;
	// std::cout << Unit_system_traits::value(nbonded_ene) << std::endl;
	// std::cout << Unit_system_traits::value(lj_ene) << std::endl;
      }
      else{
	std::cout << tot_ene << std::endl;
	// std::cout << bonded_ene << std::endl;
	// std::cout << nbonded_ene << std::endl;
	// std::cout << lj_ene << std::endl;
      }
    }
  // Molecular_potential_energy comp;
  // for(unsigned i = 0; i <  conformation_loader.get_geometric_model_ensemble().size(); i++)
  //   {
  //     Molar_energy energy =  comp(conformation_loader.get_geometric_model_ensemble()[i], S);
  //     if(options.dimensionless)
  // 	std::cout << Unit_system_traits::value(energy) << std::endl;
  //     else
  // 	std::cout << energy << std::endl;
  //   }
    
    return 0;
}

