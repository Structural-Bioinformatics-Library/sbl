#include <iostream>

#include <SBL/CSB/Least_RMSD_cartesian.hpp>
#include <SBL/CSB/Molecular_cartesian_coordinates.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
#include <SBL/CSB/Particle_info_for_proteins.hpp>

#include <SBL/IO/Molecular_covalent_structure_loader.hpp>
#include <SBL/IO/Conformation_loader.h>

#include <SBL/CSB/Conformation_traits_vector.hpp>

//Conformation definition
typedef std::vector<double> Conformation;
typedef SBL::IO::T_Conformation_loader<SBL::CSB::T_Conformation_builder_cartesian_default<Conformation>> Conformation_loader;

//Covalent Structure definition
typedef SBL::IO::T_Molecular_covalent_structure_loader<SBL::IO::Default_molecular_covalent_structure_builder> Covalent_structure_loader;
typedef typename Covalent_structure_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure Covalent_structure;

//Internal Coordinates
typedef SBL::CSB::T_Molecular_primitive_internal_coordinates
<Conformation, Covalent_structure>                             Internal_coordinates;
typedef SBL::CSB::T_Molecular_cartesian_coordinates
<Conformation, Covalent_structure>                             Cartesian_coordinates;

typedef SBL::CSB::T_Least_RMSD_cartesian<Conformation>         Distance;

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
  Covalent_structure_loader structure_loader;
  structure_loader.set_loaded_hydrogens(true);
  structure_loader.set_loaded_file_paths({argv[1]});
  structure_loader.load(true, std::cout);

  auto& mcss = structure_loader.get_molecular_covalent_structures();
  auto& cs = conformation_loader.get_conformations();

  // Ensure that at least one covalent structure and one conformation are available
  if (mcss.size() == 0 || cs.size() == 0 || cs[0].size() == 0) {
    return -1;
  }

  const Covalent_structure& S = mcss[0];
  const Conformation& C = cs[0][0];

  std::ofstream out("struct.dot");
  S.print(out);
  out.close();
  Internal_coordinates ic;
  //Iterate over bonds, bond angles and dihedral angles
  
  std::map<Covalent_structure::Bond_rep, double> bond_distances;
  for(Covalent_structure::Bonds_iterator it = S.bonds_begin(); it != S.bonds_end(); it++)
    bond_distances[*it] = ic.get_distance(C, S, S.get_particles(*it).first, S.get_particles(*it).second);
  
  std::map<Covalent_structure::Bond_angle_rep, double> bond_angles;
  for(Covalent_structure::Bond_angles_iterator it = S.bond_angles_begin(); it != S.bond_angles_end(); it++)
    bond_angles[S.get_canonical_rep(*it)] = ic.get_bond_angle(C, S, *it);
  
  std::map<Covalent_structure::Torsion_angle_rep, double> dihedral_angles;
  for(Covalent_structure::Dihedral_angles_iterator it = S.dihedral_angles_begin(); it != S.dihedral_angles_end(); it++)
    dihedral_angles[S.get_canonical_rep(*it)] = ic.get_torsion_angle(C, S, *it);

  Cartesian_coordinates cc;
  Conformation Cp = cc(S, bond_distances, bond_angles, dihedral_angles);
  std::cout << Cp << std::endl;
  std::cout << "distance : " << Distance()(C, Cp) << std::endl;
  return 0;
}
