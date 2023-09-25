//Example call : ./example_alignment_engine_sequences.exe pdb1 chains1 pdb2 chains2 occupancy

#include <iostream>

//Representation of the atoms, with attached system's label
#include <SBL/Models/Atom_with_flat_info_and_annotations_traits.hpp>

#include <SBL/CSB/Alignment_engine_sequences_seqan.hpp>
#include <SBL/CSB/Alignment_sequence.hpp>

#include <SBL/IO/Molecular_system_loader.hpp>

typedef SBL::Models::T_Atom_with_flat_info_and_annotations_traits<>            Particle_traits;

typedef SBL::CSB::T_Alignment_sequence<Particle_traits::Molecular_system::Residue>  Sequence;
typedef SBL::CSB::T_Alignment_engine_sequences_seqan<Sequence>  Alignment_engine;

typedef SBL::IO::T_Molecular_system_loader<Particle_traits::Molecular_system>      Molecular_system_loader;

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

  Sequence seq_1
    (loader.get_molecular_systems()[0]->get_model(1).residues_begin(),
     loader.get_molecular_systems()[0]->get_model(1).residues_end());
    
  Sequence seq_2
    (loader.get_molecular_systems()[1]->get_model(1).residues_begin(),
     loader.get_molecular_systems()[1]->get_model(1).residues_end());

  
  Alignment_engine engine(seq_1, seq_2);
  //These matrices contain 26X26 values from seqn 2.0.0
  //  engine.set_blosum_30();
  //  engine.set_blosum_45();
  //  engine.set_blosum_62();
    engine.set_blosum_80();
  
  engine.align();
  std::cout << "Algorithm score : " << engine.get_score() << std::endl;
  std::cout << "Identity percentage : " << engine.get_identity_percentage() << std::endl;
  std::cout << "Similarity percentage : " << engine.get_similarity_percentage() << std::endl;
  

  return 0;
}
