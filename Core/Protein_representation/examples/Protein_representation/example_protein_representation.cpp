#include <iostream>
#include <sstream>
#include <iterator>
#include <algorithm>

#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
#include <SBL/CSB/Particle_info_for_proteins.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
#include <SBL/IO/Protein_representation_loader.hpp>
typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>                               Particle_traits;
typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>                           Particle_info;
typedef SBL::CSB::T_Particle_info_traits<Particle_info>                                   Particle_info_traits;
typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                           Covalent_structure;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure> Covalent_structure_builder;
typedef std::vector<double>                                                               Conformation;
typedef SBL::IO::T_Protein_representation_loader
<Particle_traits, Covalent_structure, Covalent_structure_builder, Conformation>           Protein_representation_loader;

int main(int argc, char *argv[])
{
  if(argc < 2)
    return -1;
  
  //Loads the covalent structure from a PDB file.
  Protein_representation_loader loader;
  loader.add_input_pdb_file(argv[1]);
  // loader.add_input_pdb_list_file(1, argv[1]);
  if(argc > 2)
    loader.set_coarse_level(atoi(argv[2]));
  loader.set_loaded_water(true);
  loader.set_allow_incomplete_chains(true);
  bool b = loader.load(true, std::cout);
  if(!b)
    return -1;
  
  const Covalent_structure& S = loader.get_covalent_structure(0);
  const std::vector<Conformation>& confs = loader.get_conformations_ensemble(0);
}
