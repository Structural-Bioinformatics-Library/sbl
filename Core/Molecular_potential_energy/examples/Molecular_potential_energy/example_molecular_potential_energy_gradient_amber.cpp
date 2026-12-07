#include <algorithm>
#include <cmath>
#include <iostream>
#include <SBL/CSB/Force_field_Amber.hpp>

typedef SBL::CSB::T_Force_field_Amber<> Force_field;

// usage: example_molecular_potential_energy_gradient_amber.exe structure.pdb amber-ff14sb.xml [threshold]
// The energy and the analytic gradient of each conformation, compared with the numerical gradient of
// the package (forward differences).
int main(int argc, char *argv[])
{
  if (argc < 3) {
    std::cerr << "usage: " << argv[0] << " structure.pdb amber-ff14sb.xml [threshold]" << std::endl;
    return 1;
  }

  //! [Creating the covalent structure]
  Force_field::Covalent_structure_loader structure_loader;
  structure_loader.set_loaded_file_paths({argv[1]});
  structure_loader.set_coarse_level(0);
  structure_loader.set_loaded_hydrogens(true);
  structure_loader.load(false, std::cout);
  if(structure_loader.get_molecular_covalent_structures().empty()) {
    std::cerr << argv[1] << ": covalent structure not built" << std::endl;
    return 1;
  }
  //! [Creating the covalent structure]


  //! [Loading conformations]
  Force_field::Conformations_loader conformation_loader;
  Force_field::Conformations_loader::Molecular_system_loader& msl = conformation_loader.get_molecular_system_loader();
  msl.set_loaded_file_paths({argv[1]});
  msl.set_loaded_hydrogens(true);
  conformation_loader.load(false, std::cout);
  if(conformation_loader.get_conformations().empty() || conformation_loader.get_conformations()[0].empty()) {
    std::cerr << argv[1] << ": no conformation loaded" << std::endl;
    return 1;
  }
  //! [Loading conformations]

  //Each atom read must be a particle of the covalent structure
  const Force_field::Covalent_structure_base& S_base = structure_loader.get_molecular_covalent_structures()[0];
  if(S_base.get_number_of_embedded_particles() != conformation_loader.get_conformations()[0][0].size() / 3) {
    std::cerr << argv[1] << ": the atoms read do not match the covalent structure" << std::endl;
    return 1;
  }

  //! [Loading force field parameters]
  Force_field::Potential_energy_parameters_loader parameters_loader;
  parameters_loader.set_file_name(argv[2]);
  Force_field::set_parameters(parameters_loader);
  parameters_loader.load(true);

  //The threshold of the Lennard-Jones and Coulomb pairs, in angstroms (0: all the pairs)
  const double threshold = argc > 3 ? atof(argv[3]) : 0.;

  //The energies and gradients take a vector of covalent structures and a vector of conformations:
  //here, one of each
  const std::vector<Force_field::Covalent_structure> Ss = {Force_field::Covalent_structure(S_base, parameters_loader)};
  //! [Loading force field parameters]

  //! [Computing gradient of potential energy]
  //The energy: bonded, Lennard-Jones and Coulomb contributions, the last two with their thresholds
  const Force_field::Molecular_potential_energy energy = Force_field::make_energy(threshold, threshold);
  Force_field::Molecular_potential_energy_numerical_gradient numerical_gradient(energy);

  for(const Force_field::Conformation& C : conformation_loader.get_conformations()[0])
    {
      const std::vector<Force_field::Conformation> Cs(1, C);

      //Energy and analytic gradient, in the same visits: one vector per structure, 3 derivatives per particle
      Force_field::Molar_energy_gradients gradients;
      const Force_field::Molar_energy e = energy(Cs, Ss, gradients);

      //Numerical gradient by forward differences, for comparison
      Force_field::Molar_energy_gradients numerical_gradients;
      numerical_gradient(Cs, Ss, numerical_gradients);
      double largest = 0, difference = 0;
      for(std::size_t j = 0; j < gradients[0].size(); j++)
	{
	  largest = std::max(largest, std::abs(Force_field::Unit_system_traits::value(gradients[0][j])));
	  difference = std::max(difference, std::abs(Force_field::Unit_system_traits::value(gradients[0][j]) - Force_field::Unit_system_traits::value(numerical_gradients[0][j])));
	}

      std::cout << "energy: " << e << std::endl;
      std::cout << "largest component of the gradient: " << largest << std::endl;
      std::cout << "largest difference with the numerical gradient: " << difference << std::endl;
    }
  //! [Computing gradient of potential energy]

  return 0;
}
