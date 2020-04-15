//Example call : ./example_alignment_engine_sequences.exe pdb1 chains1 pdb2 chains2 occupancy

#include <iostream>

//Representation of the atoms, with attached system's label
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>

//Load a PDB file
#include <SBL/Models/PDB_file_loader.hpp>

#include <SBL/CSB/Alignment_engine_structures_apurva.hpp>

#include <SBL/CSB/Alignment_sequence.hpp>

typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>            Particle_traits;

typedef SBL::Models::T_PDB_file_loader<Particle_traits::Molecular_system>      Molecular_geometry_loader;

typedef SBL::CSB::T_Alignment_sequence<Particle_traits::Molecular_system::Residue> Structure;


typedef SBL::CSB::T_Alignment_engine_structures_apurva<Structure>  Alignment_engine;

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

  Structure struct_1
    (loader.get_geometric_model(0).residues_begin(),
     loader.get_geometric_model(0).residues_end());
  Structure struct_2
    (loader.get_geometric_model(1).residues_begin(),
     loader.get_geometric_model(1).residues_end());
  
  Alignment_engine engine(struct_1, struct_2);
  //These matrices contain 26X26 values from seqn 2.0.0
  //  engine.set_blosum_30();
  //  engine.set_blosum_45();
  //  engine.set_blosum_62();
    engine.set_blosum_80();
  
  engine.align();
  std::cout << "Algorithm score : " << engine.get_score() << std::endl;
  std::cout << "Identity percentage : " << engine.get_identity_percentage() << std::endl;
  std::cout << "Similarity percentage : " << engine.get_similarity_percentage() << std::endl;
  std::cout << "dRMSD : " << engine.get_dRMSD() << std::endl;
  std::cout << "lRMSD : " << engine.get_lRMSD() << std::endl;
  

  return 0;
}
