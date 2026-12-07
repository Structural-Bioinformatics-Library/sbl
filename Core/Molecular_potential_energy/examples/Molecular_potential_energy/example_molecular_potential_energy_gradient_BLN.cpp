#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>

#include <SBL/CSB/Force_field_BLN.hpp>

typedef SBL::CSB::T_Force_field_BLN<> Force_field;

// usage: example_molecular_potential_energy_gradient_BLN.exe conformations.txt bln69.xml [particle]
// The analytic gradient of each conformation: that of each contribution for one particle (default: 30), and
// the comparison of the total with the numerical gradient of the package (forward differences).
int main(int argc, char *argv[])
{
  if (argc < 3) {
    std::cerr << "usage: " << argv[0] << " conformations.txt bln69.xml [particle]" << std::endl;
    return 1;
  }
  const int p = argc > 3 ? std::atoi(argv[3]) : 30;

  //Loads the conformations
  Force_field::Conformations_loader conformation_loader;
  conformation_loader.set_point_file_names({argv[1]});
  conformation_loader.load(false, std::cout);
  if(conformation_loader.get_conformations().empty()) {
    std::cerr << argv[1] << ": no conformation loaded" << std::endl;
    return 1;
  }

  //Loads the BLN parameters
  Force_field::Potential_energy_parameters_loader parameters;
  parameters.set_file_name(argv[2]);
  Force_field::set_parameters(parameters);
  parameters.load(false);

  //Builds the covalent structure of BLN69, then the covalent structure the energy works on, with its
  //parameters. The gradients take a vector of covalent structures and a vector of conformations: here,
  //one of each.
  Force_field::Covalent_structure_base S_base;
  Force_field::Covalent_structure_builder()(S_base);
  const std::vector<Force_field::Covalent_structure> Ss = {Force_field::Covalent_structure(S_base, parameters)};

  //! [Computing gradient of potential energy]
  //The energy, its bonded contributions (bonds, angles, dihedrals) and its non-bonded one
  const Force_field::Molecular_potential_energy energy;
  const Force_field::Bonded_contributions& bonded = energy.get_contribution<0>();
  const Force_field::Non_bonded_contributions& non_bonded = energy.get_contribution<1>();
  const Force_field::Molecular_potential_energy_numerical_gradient numerical_gradient(energy);

  //The gradient of particle p in a gradient: its 3 derivatives
  auto particle = [p](const Force_field::Molar_energy_gradients& gradients) {
    return "(" + std::to_string(Force_field::Unit_system_traits::value(gradients[0][3*p])) + ", " +
           std::to_string(Force_field::Unit_system_traits::value(gradients[0][3*p+1])) + ", " +
           std::to_string(Force_field::Unit_system_traits::value(gradients[0][3*p+2])) + ")";
  };

  for(const Force_field::Conformation& C : conformation_loader.get_conformations()[0]) {
    const std::vector<Force_field::Conformation> Cs(1, C);

    //The energy and its gradient, then the gradient of each contribution: one vector per structure,
    //3 derivatives per particle
    Force_field::Molar_energy_gradients total, bonds, angles, dihedrals, lennard_jones;
    const Force_field::Molar_energy e = energy(Cs, Ss, total);
    bonded.get_contribution<0>()(Cs, Ss, bonds);
    bonded.get_contribution<1>()(Cs, Ss, angles);
    bonded.get_contribution<2>()(Cs, Ss, dihedrals);
    non_bonded(Cs, Ss, lennard_jones);

    //The numerical gradient, for comparison
    Force_field::Molar_energy_gradients numerical;
    numerical_gradient(Cs, Ss, numerical);
    double largest = 0, difference = 0;
    for(std::size_t j = 0; j < total[0].size(); j++) {
      largest = std::max(largest, std::abs(Force_field::Unit_system_traits::value(total[0][j])));
      difference = std::max(difference, std::abs(Force_field::Unit_system_traits::value(total[0][j]) - Force_field::Unit_system_traits::value(numerical[0][j])));
    }

    std::cout << "energy: " << e << std::endl;
    std::cout << "gradient of particle " << p << ":" << std::endl;
    std::cout << "  bonds        : " << particle(bonds) << std::endl;
    std::cout << "  angles       : " << particle(angles) << std::endl;
    std::cout << "  dihedrals    : " << particle(dihedrals) << std::endl;
    std::cout << "  Lennard-Jones: " << particle(lennard_jones) << std::endl;
    std::cout << "  total        : " << particle(total) << std::endl;
    std::cout << "largest component of the gradient: " << largest << std::endl;
    std::cout << "largest difference with the numerical gradient: " << difference << std::endl << std::endl;
  }
  //! [Computing gradient of potential energy]

  return 0;
}
