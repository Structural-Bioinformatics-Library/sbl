#include <iostream>


#include "Force_field_atomic.hpp"

int main(int argc, char *argv[])
{
  if(argc < 4)
    return -1;
  
  //! [Loading conformations]
  Conformations_loader conformation_loader;
  conformation_loader.set_loaded_hydrogen(true);
  conformation_loader.add_input_pdb_file_name(argv[1]);
  conformation_loader.load(false, std::cout);
  //! [Loading conformations]
  
  //! [Loading force field parameters]
  Potential_energy_parameters parameters;
  parameters.set_file_name(argv[2]);

  std::string mode = "charmm";
  if(argc > 4)
    mode = argv[4];
  if(mode.compare("charmm") == 0)
    {
      parameters.set_metric_scale_factor(1);//CHARMM metric scale in Angstrom
      parameters.set_is_degree(true);//CHARMM angles in degree
    }
  if(mode.compare("amber") == 0)
    {
      parameters.set_metric_scale_factor(.1);//Amber metric scale in nanometer
      parameters.set_is_degree(false);//Amber angles in radian
    }
  
  parameters.load(true);
  //! [Loading force field parameters]
      
  //! [Creating the covalent structure]
  Covalent_structure_loader structure_loader;
  structure_loader.add_input_file_name(argv[3]);
  structure_loader.set_coarse_level(0);
  structure_loader.load(false, std::cout);
  Covalent_structure S = structure_loader.get_covalent_structure(0);
  //! [Creating the covalent structure]
  
  //! [Computing potential energy]
  Bonded_contributions bc_funct;
  Non_bonded_contributions nbc_funct;
  Urey_Bradley_contribution ub_funct;
  CMap_contribution cm_funct;
  if(argc > 5)
    Non_bonded_visitor::set_threshold(atof(argv[5]));
  
  for(unsigned i = 0; i <  conformation_loader.get_geometric_model_ensemble().size(); i++)
    {
      Non_bonded_visitor::set_geometry(conformation_loader.get_geometric_model_ensemble()[i]);
      FT bcub = ub_funct(conformation_loader.get_geometric_model_ensemble()[i], S);
      FT bcb =  bc_funct.get_bond_lengths_contribution(conformation_loader.get_geometric_model_ensemble()[i], S);
      FT bca =  bc_funct.get_bond_angles_contribution(conformation_loader.get_geometric_model_ensemble()[i], S);
      FT bct =  bc_funct.get_dihedral_angles_contribution(conformation_loader.get_geometric_model_ensemble()[i], S);
      FT bci =  bc_funct.get_improper_angles_contribution(conformation_loader.get_geometric_model_ensemble()[i], S);
      FT cm = cm_funct(conformation_loader.get_geometric_model_ensemble()[i], S);
      FT nbc = nbc_funct(conformation_loader.get_geometric_model_ensemble()[i], S);
      std::cout << std::setprecision(20);
      std::cout << "bonds        : " << bcb << std::endl;
      std::cout << "angles       : " << bca << std::endl;
      std::cout << "urey-bradley : " << bcub << std::endl;
      std::cout << "propers      : " << bct << std::endl;
      std::cout << "cmap         : " << cm << std::endl;
      std::cout << "impropers    : " << bci << std::endl;
      std::cout << "non-bonded   : " << nbc << std::endl;
      std::cout << "Total        : " << (bcb + bca + bcub + bct + bci + nbc + cm) << " kCal/mole" << std::endl;
    }
  //! [Computing potential energy]

  return 0;
}
