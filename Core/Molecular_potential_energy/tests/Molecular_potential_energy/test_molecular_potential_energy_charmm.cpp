#include <iostream>


#include "Force_field_atomic_charmm.hpp"

int main(int argc, char *argv[])
{
  if(argc < 4)
    return -1;
      
  //! [Creating the covalent structure]
  Covalent_structure_loader structure_loader;
  structure_loader.add_input_file_name(argv[1]);
  structure_loader.set_loaded_water(true);
  structure_loader.set_coarse_level(0);
  structure_loader.load(true, std::cout);
  Covalent_structure S = structure_loader.get_covalent_structure(0);
  //! [Creating the covalent structure]
  
  //! [Loading conformations]
  Conformations_loader conformation_loader;
  conformation_loader.set_loaded_hydrogen(true);
  conformation_loader.set_loaded_water(true);
  conformation_loader.add_input_pdb_file_name(argv[2]);
  conformation_loader.load(true, std::cout);
  //! [Loading conformations]
  
  //! [Loading force field parameters]
  Potential_energy_parameters parameters;
  parameters.set_file_name(argv[3]);
  parameters.set_is_nanometer(false);//CHARMM metric scale in Angstrom
  parameters.set_is_degree(true);//CHARMM angles in degree
  parameters.set_is_kilojoule(false);//CHARMM constants are for calories
  parameters.set_is_coulomb(true);
  parameters.load(true);
  //! [Loading force field parameters]
  
  //! [Computing potential energy]
  Bonded_contributions bc_funct;
  Non_bonded_contributions nbc_funct;
  Urey_Bradley_contribution ub_funct;
  if(argc > 4)
    Non_bonded_visitor::set_threshold(atof(argv[4]));
  
  for(unsigned i = 0; i <  conformation_loader.get_geometric_model_ensemble().size(); i++)
    {
      Non_bonded_visitor::set_geometry(conformation_loader.get_geometric_model_ensemble()[i]);
      Molar_energy bcub = ub_funct(conformation_loader.get_geometric_model_ensemble()[i], S);
      Molar_energy bcb =  bc_funct.get_bond_lengths_contribution(conformation_loader.get_geometric_model_ensemble()[i], S);
      Molar_energy bca =  bc_funct.get_bond_angles_contribution(conformation_loader.get_geometric_model_ensemble()[i], S);
      Molar_energy bct =  bc_funct.get_dihedral_angles_contribution(conformation_loader.get_geometric_model_ensemble()[i], S);
      Molar_energy bci =  bc_funct.get_improper_angles_contribution(conformation_loader.get_geometric_model_ensemble()[i], S);
      Molar_energy nbc = nbc_funct(conformation_loader.get_geometric_model_ensemble()[i], S);
      std::cout << std::setprecision(20);
      std::cout << "bonds        : " << bcb << std::endl;
      std::cout << "angles       : " << bca << std::endl;
      std::cout << "urey-bradley : " << bcub << std::endl;
      std::cout << "propers      : " << bct << std::endl;
      std::cout << "impropers    : " << bci << std::endl;
      std::cout << "non-bonded   : " << nbc << std::endl;
      std::cout << "Total        : " << (bcb + bca + bcub + bct + bci + nbc
					 ) << std::endl;
    }
  //! [Computing potential energy]

  return 0;
}
