//Example call : ./example_alignment_engine_sequences.exe pdb1 chains1 pdb2 chains2 occupancy

#include <iostream>

//Representation of the atoms, with attached system's label
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>

#include <SBL/Modules/Alignment_structures_module.hpp>

#include <SBL/CSB/Alignment_sequence.hpp>

#include <SBL/IO/Molecular_system_loader.hpp>

typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>            Particle_traits;

typedef SBL::IO::T_Molecular_system_loader<Particle_traits::Molecular_system>      Molecular_system_loader;


//Module Traits
class Module_traits
{
public:

  typedef double FT;

  typedef SBL::CSB::T_Alignment_sequence<Particle_traits::Molecular_system::Residue>          Structure;

  typedef SBL::CSB::T_Least_RMSD_cartesian<CGAL::Cartesian_d<FT>::Point_d> Molecular_distance;

};//end class Module_traits;


typedef SBL::Modules::T_Alignment_structures_module<Module_traits>  Alignment_structures_module;

int main(int argc, char *argv[])
{
  if(argc < 6)
    return -1;
  
  //Loads a PDB file.
  Molecular_system_loader loader;
  loader.set_loaded_water(false);
  loader.set_loaded_occupancy_mode(atoi(argv[5]));
  loader.set_loaded_file_paths({argv[1], argv[3]});
  loader.set_loaded_chains({{argv[2]}, {argv[4]}});
  loader.load(true, std::cout);

  //Runs the alignment and dump statistics.
  Alignment_structures_module alignment_module;
  alignment_module.get_first_structure() = new Module_traits::Structure
    (loader.get_molecular_systems()[0]->get_model(1).residues_begin(),
     loader.get_molecular_systems()[0]->get_model(1).residues_end());
  alignment_module.get_second_structure() = new Module_traits::Structure
    (loader.get_molecular_systems()[1]->get_model(1).residues_begin(),
     loader.get_molecular_systems()[1]->get_model(1).residues_end());
  alignment_module.run(true, std::cout);
  alignment_module.statistics(std::cout);
  alignment_module.report("alignment_module_");
}
