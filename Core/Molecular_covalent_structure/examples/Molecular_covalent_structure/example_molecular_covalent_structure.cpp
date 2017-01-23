#include <iostream>
#include <sstream>
#include <iterator>
#include <algorithm>

#include <SBL/CSB/Particle_info_for_force_field.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
#include <SBL/IO/Molecular_covalent_structure_loader_from_PDB.hpp>

typedef SBL::CSB::Particle_info_for_force_field                              Particle_info;
typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>              Covalent_structure;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure> Covalent_structure_builder;
typedef SBL::IO::T_Molecular_covalent_structure_loader_from_PDB
<Covalent_structure, Covalent_structure_builder>                             Covalent_structure_loader;

int main(int argc, char *argv[])
{
  if(argc < 2)
    return -1;
  
  //Loads the covalent structure from a PDB file.
  Covalent_structure_loader loader;
  loader.add_input_file_name(argv[1]);
  if(argc > 2)
    loader.set_coarse_level(atoi(argv[2]));
  loader.load(true, std::cout);

  
  
  Covalent_structure S = loader.get_covalent_structure(0);
  std::ofstream out("structure.dot");
  S.print(out);
  out.close();
  return 0;
}
