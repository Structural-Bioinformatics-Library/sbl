//! \sbl_add_program_to_Applications{sbl-protein-info.exe, Loads a PDB file and prints a number of statistics about the loaded polypetidic chains, Protein_representation}
    
#include <iostream>
#include <sstream>
#include <fstream>
#include <iterator>
#include <algorithm>
#include <SBL/Models/Atom_with_hierarchical_info_and_annotations_traits.hpp>
#include <SBL/CSB/Particle_info_for_proteins.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
#include <SBL/IO/Protein_representation_loader.hpp>
#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
#include <SBL/CSB/Polypeptide_chain_representation.hpp>
#include <SBL/CSB/Protein_representation.hpp>
#include <SBL/CSB/Conformation_traits_vector.hpp>

typedef SBL::Models::T_Atom_with_hierarchical_info_and_annotations_traits<>  Particle_traits;
typedef Particle_traits::Annotator_default                                   Particle_annotator;

typedef typename Particle_traits::Get_geometric_representation               Get_geometric_representation;
typedef typename Particle_traits::Geometric_kernel                           K3;

typedef typename K3::FT FT;
typedef typename K3::Point_3 Point_3;

typedef typename Particle_traits::Molecular_system                                        Molecular_system;
typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>                           Particle_info;
typedef SBL::CSB::T_Particle_info_traits<Particle_info>                                   Particle_info_traits;

typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                           Covalent_structure;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure> Covalent_structure_builder;

typedef std::vector<double>                                                               Conformation;

typedef SBL::CSB::T_Molecular_primitive_internal_coordinates
<Conformation, Covalent_structure>                                                        Internal_coordinates;

typedef SBL::CSB::T_Polypeptide_chain_representation <Particle_traits, Covalent_structure, Conformation>   Polypeptide_chain_representation;

typedef SBL::CSB::T_Protein_representation<Polypeptide_chain_representation> Protein_representation;

typedef SBL::IO::T_Protein_representation_loader<Protein_representation>           Protein_rep_loader;


void parse_command_line(int argc, char *argv[], Protein_rep_loader& loader)
{
  boost::program_options::options_description description("Options");

  bool help = false;
  
  description.add_options()
    ("help,h", boost::program_options::bool_switch(&help)->implicit_value(true)->default_value(false), "Print this help message");

  description.add(loader.add_options());
  
  boost::program_options::variables_map vm; 
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);

  if(argc == 1 || help)
    {
      std::cout << description << std::endl;
      exit(EXIT_SUCCESS);
    }
}

 
void cartesian_coordinates(Polypeptide_chain_representation& P, Particle_annotator& particle_annotator) {
    std::string coordinates_file = "coordinates_" ;
    std::string chain_id(1, P.get_chain_id());
    coordinates_file.append(chain_id);
    coordinates_file.append(".txt");
    std::ofstream file(coordinates_file);
    
    if (file.is_open()) {
        for(Polypeptide_chain_representation::Atoms_iterator it = P.atoms_begin(); it != P.atoms_end(); it++)
        {
          auto atom = *it;
          std::string element = (*it).element();
          Point_3 p = Get_geometric_representation()(atom).point();
          particle_annotator(*it);
          auto ann = (*it).get_annotations();
          //file << atom.element() << " " << atom.atom_name() << " " ;
	  file << p.x() << " " << p.y() << " " << p.z() << " " << ann.radius << std::endl ;
          // std::cout << element  << std::endl ;
        }
    }
    file.close();
}

  
int main(int argv, char** argc){
  
  Protein_rep_loader loader;
  Particle_annotator particle_annotator;
  particle_annotator.load(true, std::cout);
  parse_command_line(argv, argc, loader);
  bool b = loader.load(true, std::cout);
  
  if(!b)
    return -1;

  Protein_representation& prot = *(loader.get_protein_representations()[0]);

  for(Protein_representation::Polypeptide_chains_iterator
	it = prot.chains_begin(); it != prot.chains_end(); it++)
    cartesian_coordinates(it->second, particle_annotator);

  return 0;

}

