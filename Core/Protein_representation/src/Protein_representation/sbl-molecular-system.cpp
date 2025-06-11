//! \sbl_add_program_to_Applications{sbl-protein-info.exe, Loads a PDB file and prints a number of statistics about the loaded polypetidic chains, Protein_representation}

#include <iostream>
#include <sstream>
#include <iterator>
#include <algorithm>
#include <math.h>
#include <SBL/IO/Molecular_system_loader.hpp>

#include <SBL/CSB/Molecular_system.h>
#include <SBL/CSB/Default_system_items.hpp>
#include <SBL/CSB/CGAL/EPIC_kernel_with_atom.h>



typedef SBL::CSB::Molecular_system<SBL::CSB::Default_system_items, SBL::CSB::EPIC_kernel_with_atom::Point_3> Molecular_system;
typedef SBL::IO::T_Molecular_system_loader<Molecular_system> Molecular_system_loader;

  
int main(int argc, char** argv){
  
  
  std::string file_path = argv[1];

  Molecular_system_loader msl;
  msl.set_loaded_file_paths({file_path});

  bool b = msl.load(0, std::cout);
  if(!b) { std::cerr << __LINE__ << std::endl; return -1; }

  return 0;

}

