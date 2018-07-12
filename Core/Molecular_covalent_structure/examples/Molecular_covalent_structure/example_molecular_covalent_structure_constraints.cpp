#include <iostream>
#include <sstream>
#include <iterator>
#include <algorithm>

#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
#include <SBL/Models/Conformation_traits_vector.hpp>
#include <SBL/CSB/Particle_info_for_proteins.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_constraints_for_proteins.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
#include <SBL/IO/Molecular_covalent_structure_loader_from_PDB.hpp>

typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>                  Particle_traits;
typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>              Particle_info;
typedef SBL::CSB::T_Particle_info_traits<Particle_info>                      Particle_info_traits;
typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>              Covalent_structure;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure> Covalent_structure_builder;
typedef SBL::IO::T_Molecular_covalent_structure_loader_from_PDB
<Particle_traits, Covalent_structure, Covalent_structure_builder>            Covalent_structure_loader;

typedef std::vector<double> Conformation;
typedef SBL::CSB::T_Molecular_covalent_structure_constraints_for_proteins<Covalent_structure, Conformation> Constraints;

int main(int argc, char *argv[])
{
  if(argc < 3)
    return -1;
  
  //Loads the covalent structure from a PDB file.
  Covalent_structure_loader loader;
  loader.add_input_file_name(argv[1]);
  loader.set_loaded_water(true);
  loader.set_allow_incomplete_chains(true);
  bool b = loader.load(true, std::cout);
  if(!b)
    return -1;
  
  Covalent_structure S = loader.get_covalent_structure(0);

  Constraints constraints(S);
  if(argc > 2)
    constraints.load(argv[2]);

  Conformation conf;
  std::ifstream inFile;
  inFile.open(argv[3]);
  int size;
  inFile >> size;
  conf.resize(size);
  for(int i =0; i < size; i++){
      inFile >> conf[i];
  }

  std::cout << constraints(conf) << std::endl;
  
  return 0;
}
