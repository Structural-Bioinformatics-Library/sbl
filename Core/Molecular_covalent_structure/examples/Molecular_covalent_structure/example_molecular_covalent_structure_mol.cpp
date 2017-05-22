#include <iostream>
#include <sstream>
#include <iterator>
#include <algorithm>

#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_molecules.hpp>
#include <SBL/IO/Molecular_covalent_structure_loader_from_MOL.hpp>

typedef SBL::CSB::T_Molecular_covalent_structure<>                                         Covalent_structure;
typedef SBL::IO::T_Molecular_covalent_structure_loader_from_MOL
<Covalent_structure>                                                                       Covalent_structure_loader;

int main(int argc, char *argv[])
{
  if(argc < 2)
    return -1;
  
  //Loads the covalent structure from a MOL file.
  Covalent_structure_loader loader;
  loader.add_input_file_name(argv[1]);
  loader.load(true, std::cout);

  Covalent_structure S = loader.get_covalent_structure(0);
  std::ofstream out("structure.dot");
  S.print(out);
  out.close();
  return 0;
}
