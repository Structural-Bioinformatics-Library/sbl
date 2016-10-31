#include <iostream>

#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder.hpp>
#include <SBL/IO/Molecular_covalent_structure_loader.hpp>
#include <SBL/Models/Atom_with_flat_info_traits.hpp>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>

typedef SBL::Models::T_Atom_with_flat_info_traits<>                            Particle_traits;
typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>      Molecular_geometry_loader;
typedef SBL::CSB::T_Molecular_covalent_structure<> Covalent_structure;
typedef SBL::CSB::T_Molecular_covalent_structure_builder<Covalent_structure> Covalent_structure_builder;
typedef SBL::IO::T_Molecular_covalent_structure_loader<Covalent_structure, Covalent_structure_builder> Covalent_structure_loader;

int main(int argc, char *argv[])
{
  if(argc < 2)
    return -1;
  /*
    TODO

    There are two main problems now :

    -- If a vertex in the covalent structure has no attributed
       particle in the conformation, it should be ignored.
   */

  
  //Loads a PDB file.
  Covalent_structure_loader loader;
  loader.add_input_file_name(argv[1]);
  if(argc >= 2)
    loader.set_coarse_level(atoi(argv[2]));
  loader.load(true, std::cout);

  Covalent_structure C = loader.get_covalent_structure(0);
  return 0;
}
