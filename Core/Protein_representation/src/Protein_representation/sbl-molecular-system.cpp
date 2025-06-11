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
  
  boost::program_options::options_description description("Options");

  bool help = false;
  
  description.add_options()
    ("help,h", boost::program_options::bool_switch(&help)->implicit_value(true)->default_value(false), "Print this help message")
    ("file,f", boost::program_options::value<std::string>(), "mmCIF file to parse");

 
  boost::program_options::variables_map vm; 
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);

  if(argc <= 1 || help)
    {
      std::cout << description << std::endl;
      exit(EXIT_SUCCESS);
    }
   
  std::string file_path = vm["file"].as<std::string>();

  Molecular_system_loader msl;
  msl.set_loaded_file_paths({file_path});

  bool b = msl.load(0, std::cout);
  if(!b) { return -1; }

  return 0;

}

