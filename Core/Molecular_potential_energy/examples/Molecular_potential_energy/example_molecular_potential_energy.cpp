#include <iostream>

#include <SBL/CSB/Molecular_potential_energy.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/Models/Atom_with_flat_info_traits.hpp>
#include <SBL/Models/Potential_energy_parameters_BLN.hpp>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>

typedef SBL::Models::T_Atom_with_flat_info_traits<>                            Particle_traits;
typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>      Molecular_geometry_loader;
typedef SBL::CSB::T_Molecular_covalent_structure<Particle_traits::Particle_type> Covalent_structure;

typedef SBL::Models::Potential_energy_parameters_BLN                           Potential_energy_parameters;

typedef SBL::CSB::T_Molecular_potential_energy<Covalent_structure, Potential_energy_parameters> Potential_energy;

int main(int argc, char *argv[])
{
  if(argc < 2)
    return -1;
  
  //Loads a PDB file.
  Molecular_geometry_loader loader;
  loader.add_input_file_name(argv[1]);
  loader.load(true, std::cout);

  std::vector<Particle_traits::Particle_type> atoms(loader.get_geometric_model().atoms_begin(),
						    loader.get_geometric_model().atoms_end());

  Covalent_structure C;
  unsigned nb_particles = 0;
  for(unsigned i = 0; i < atoms.size(); i++)
    if(atoms[i].atom_name() == "Ca")
      {
	Covalent_structure::Particle_rep p = C.add_particle(atoms[i]);
	if(p > 0)
	  C.add_bond(p-1, p);
      }

  return 0;
}
