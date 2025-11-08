#include <iostream>
#include <sstream>
#include <iterator>
#include <algorithm>

// The biomols builder, which handles both proteins and NA
#include <SBL/CSB/Molecular_covalent_structure_instantiations.hpp>
#include <SBL/CSB/Molecular_covalent_structure_constraints_for_proteins.hpp>

#include <SBL/CSB/Conformation_traits_vector.hpp>

// Recall that the MCS_loader inherits from the Molecular_system_loader
typedef SBL::CSB::MCS_loader_biomols_HIT MCS_loader;
typedef typename MCS_loader::Molecular_covalent_structure_builder::Molecular_covalent_structure Covalent_structure;

typedef std::vector<double> Conformation;
typedef SBL::CSB::T_Molecular_covalent_structure_constraints_for_proteins<Covalent_structure, Conformation> Constraints;


int main(int argc, char *argv[])
{
  if(argc < 3) {
    return -1;
  }

  //Loads the covalent structure from a PDB file.
  MCS_loader mcsl;
  mcsl.set_loaded_file_paths({argv[1]});
  mcsl.set_loaded_water(true);
  mcsl.set_allow_incomplete_chains(true);
  bool b = mcsl.load(true, std::cout);
  if(!b) {
    return -1;
  }
  
  Covalent_structure S = mcsl.get_molecular_covalent_structures()[0];

  Constraints constraints(S);
  if(argc > 2) {
    constraints.load(argv[2]);
  }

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
