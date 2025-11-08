#include <iostream>

#include <SBL/CSB/Molecular_covalent_structure_instantiations.hpp>

#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
#include <SBL/IO/Conformation_loader.h>
#include <SBL/CSB/Conformation_traits_vector.hpp>

//Covalent Structure definition
//typedef SBL::IO::Default_molecular_covalent_structure_loader Covalent_structure_loader;
//typedef typename Covalent_structure_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure Covalent_structure;
typedef SBL::CSB::MCS_loader_biomols_HIT MCS_loader;
typedef typename MCS_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure Covalent_structure;


//Conformation definition
typedef std::vector<double> Conformation;
typedef SBL::IO::T_Conformation_loader<SBL::CSB::T_Conformation_builder_cartesian_default<Conformation>> Conformation_loader;


//Internal Coordinates
typedef SBL::CSB::T_Molecular_primitive_internal_coordinates
<Conformation, Covalent_structure>                             Internal_coordinates;

int main(int argc, char *argv[])
{
  if(argc < 2) {
    return -1;
  }

  //Loads a PDB file.
  Conformation_loader conformation_loader;
  auto& msl = conformation_loader.get_molecular_system_loader();
  msl.set_loaded_hydrogens(true);
  msl.set_loaded_file_paths({argv[1]});
  conformation_loader.load(true, std::cout);

  //Loads a covalent structure from the same PDB file.
  MCS_loader mcsl;
  mcsl.set_loaded_file_paths({argv[1]});
  mcsl.load(true, std::cout);

  auto& mcss = mcsl.get_molecular_covalent_structures();
  auto& cs = conformation_loader.get_conformations();

  // Ensure that at least one covalent structure and one conformation are available
  if (mcss.size() == 0 || cs.size() == 0 || cs[0].size() == 0) {
    return -1;
  }

  const Covalent_structure& S = mcss[0];
  const Conformation& C = cs[0][0];

  Internal_coordinates ic;
  //Iterate over bonds, bond angles and dihedral angles
  std::vector<double> bond_distances;
  ic.get_bond_distances(C, S, std::back_inserter(bond_distances));
  std::vector<double> bond_angles;
  ic.get_bond_angles(C, S, std::back_inserter(bond_angles));
  std::vector<double> dihedral_angles;
  ic.get_dihedral_angles(C, S, std::back_inserter(dihedral_angles));

  std::cout << "bond distances : " << bond_distances.size() << std::endl;
  std::cout << "bond angles : " << bond_angles.size() << std::endl;
  std::cout << "dihedral angles : " << dihedral_angles.size() << std::endl;

  return 0;
}
