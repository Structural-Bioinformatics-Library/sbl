#include <iostream>

#include <SBL/CSB/Force_field_BLN.hpp>

typedef SBL::CSB::T_Force_field_BLN<> Force_field;

// usage: example_molecular_potential_energy_BLN.exe conformations.txt bln69.xml
int main(int argc, char *argv[])
{
  if (argc < 3) {
    std::cerr << "usage: " << argv[0] << " conformations.txt bln69.xml" << std::endl;
    return 1;
  }
  //Loads a a conformation file.
  Force_field::Conformations_loader conformation_loader;
  conformation_loader.set_point_file_names({argv[1]});
  conformation_loader.load(true, std::cout);
  if(conformation_loader.get_conformations().empty()) {
    std::cerr << argv[1] << ": no conformation loaded" << std::endl;
    return 1;
  }

  //Loads BLN parameters.
  Force_field::Potential_energy_parameters_loader parameters;
  parameters.set_file_name(argv[2]);
  Force_field::set_parameters(parameters);
  parameters.load(true);

  //Creates the linear covalent structure from knowledge of it, then the covalent structure the energy
  //works on, with its parameters. The energies take a vector of covalent structures and a vector of
  //conformations: here, one of each.
  Force_field::Covalent_structure_base S_base;
  Force_field::Covalent_structure_builder()(S_base);
  const std::vector<Force_field::Covalent_structure> Ss = {Force_field::Covalent_structure(S_base, parameters)};

  Force_field::Bonded_contributions calculator_bonded;
  Force_field::Non_bonded_contributions calculator_non_bonded;
  for(const Force_field::Conformation& C : conformation_loader.get_conformations()[0])
    {
      const std::vector<Force_field::Conformation> Cs(1, C);
      Force_field::Molar_energy b1 = calculator_bonded.get_contribution<0>()(Cs, Ss);
      Force_field::Molar_energy b2 = calculator_bonded.get_contribution<1>()(Cs, Ss);
      Force_field::Molar_energy b3 = calculator_bonded.get_contribution<2>()(Cs, Ss);
      Force_field::Molar_energy nb = calculator_non_bonded(Cs, Ss);
      std::cout << "bonds        : " << b1 << std::endl;
      std::cout << "angles       : " << b2 << std::endl;
      std::cout << "dihedrals    : " << b3 << std::endl;
      std::cout << "non-bonded   : " << nb << std::endl;
      std::cout << "Total        : " << (b1 + b2 + b3 + nb) << std::endl;
      std::cout << std::endl;
    }

  return 0;
}
