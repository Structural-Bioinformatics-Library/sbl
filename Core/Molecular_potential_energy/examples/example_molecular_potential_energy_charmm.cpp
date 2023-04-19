#include <iostream>


#include "Force_field_atomic_charmm.hpp"

int main(int argc, char *argv[])
{
  if (argc < 3) {
    return -1;
  }
      
  //! [Creating the covalent structure]
  Covalent_structure_loader structure_loader;
  structure_loader.set_loaded_file_paths({argv[1]});
  structure_loader.set_loaded_water(true);
  structure_loader.set_coarse_level(0);
  structure_loader.load(true, std::cout);
  const Covalent_structure& S = structure_loader.get_molecular_covalent_structures()[0][0];
  //! [Creating the covalent structure]
  
  //! [Loading conformations]
  Conformations_loader conformation_loader;
  Conformations_loader::Molecular_system_loader& msl = conformation_loader.get_molecular_system_loader();
  msl.set_loaded_hydrogens(true);
  msl.set_loaded_water(true);
  msl.set_loaded_file_paths({argv[1]});
  conformation_loader.load(true, std::cout);
  //! [Loading conformations]
  
  //! [Loading force field parameters]
  Potential_energy_parameters parameters;
  parameters.set_file_name(argv[2]);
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
  if(argc > 3) {
    Non_bonded_visitor::set_threshold(atof(argv[3]));
  }
  
  for(unsigned i = 0; i <  conformation_loader.get_conformations()[0].size(); i++)
    {
      Non_bonded_visitor::set_geometry(conformation_loader.get_conformations()[0][i]);
      Molar_energy bcub = ub_funct(conformation_loader.get_conformations()[0][i], S);
      Molar_energy bcb =  bc_funct.get_bond_lengths_contribution(conformation_loader.get_conformations()[0][i], S);
      Molar_energy bca =  bc_funct.get_bond_angles_contribution(conformation_loader.get_conformations()[0][i], S);
      Molar_energy bct =  bc_funct.get_dihedral_angles_contribution(conformation_loader.get_conformations()[0][i], S);
      Molar_energy nbc = nbc_funct(conformation_loader.get_conformations()[0][i], S);
      std::cout << std::setprecision(20);
      std::cout << "bonds        : " << bcb << std::endl;
      std::cout << "angles       : " << bca << std::endl;
      std::cout << "urey-bradley : " << bcub << std::endl;
      std::cout << "propers      : " << bct << std::endl;
      std::cout << "non-bonded   : " << nbc << std::endl;
      std::cout << "Total        : " << (bcb + bca + bcub + bct + nbc
					 ) << std::endl;
    }
  //! [Computing potential energy]

  return 0;
}
