//Example call : ./example_alignment_engine_sequences.exe pdb1 chains1 pdb2 chains2 occupancy

#include <iostream>

//Representation of the atoms, with attached system's label
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>

#include <SBL/Modules/Alignment_structures_module.hpp>

#include <SBL/CSB/Alignment_sequence.hpp>

typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>            Particle_traits;

typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>      Molecular_geometry_loader;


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
  Molecular_geometry_loader loader;
  loader.set_loaded_water(false);
  loader.set_occupancy_factor(atoi(argv[5]));
  loader.add_input_file_name(argv[1]);
  loader.set_loaded_chains(0, argv[2]);
  loader.add_input_file_name(argv[3]);
  loader.set_loaded_chains(1, argv[4]);
  loader.load(true, std::cout);

  //Runs the alignment and dump statistics.
  Alignment_structures_module alignment_module;
  alignment_module.get_first_structure() = new Module_traits::Structure
    (loader.get_geometric_model(0).residues_begin(),
     loader.get_geometric_model(0).residues_end());
  alignment_module.get_second_structure() = new Module_traits::Structure
    (loader.get_geometric_model(1).residues_begin(),
     loader.get_geometric_model(1).residues_end());
  alignment_module.run(true, std::cout);
  alignment_module.statistics(std::cout);
  alignment_module.report("alignment_module_");
}
