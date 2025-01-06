//! \sbl_add_program_to_Applications{sbl-protein-ramachandran.exe, Loads one or more PDB file(s) and prints the Ramachandran plot following the target strategy, Protein_representation}

#include <iostream>
#include <sstream>
#include <iterator>
#include <algorithm>

#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>

/*
#include <SBL/CSB/Particle_info_for_proteins.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
*/

// The biomols builder, which handles both proteins and NA
#include <SBL/CSB/Molecular_covalent_structure_builder_biomolecules.hpp>
// The loader parameterized by the builder
#include <SBL/IO/Molecular_covalent_structure_loader.hpp>

#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
#include <SBL/CSB/Polypeptide_chain_representation.hpp>
#include <SBL/CSB/Protein_representation.hpp>
#include <SBL/CSB/Conformation_traits_vector.hpp>

#include <SBL/IO/Protein_representation_loader.hpp>
#include <SBL/IO/Conformation_loader.h>
#include <SBL/IO/PathFileToPaths.h>

typedef double FT;
typedef std::vector<FT>                                                                   Conformation;
typedef SBL::CSB::T_Conformation_traits<Conformation>                                  Conformation_traits;
typedef SBL::CSB::T_Conformation_builder_cartesian_default<Conformation>               Conformation_builder;
typedef SBL::IO::T_Conformation_loader<Conformation_builder>                              Conformations_loader;

typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>                               Particle_traits;
typedef typename Particle_traits::Molecular_system                                        Molecular_system;
typedef SBL::CSB::T_Particle_info_for_biomolecules<Particle_traits>                           Particle_info;
typedef SBL::CSB::T_Particle_info_traits<Particle_info>                                   Particle_info_traits;

typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                           Covalent_structure;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure> Covalent_structure_builder;

typedef SBL::CSB::T_Molecular_primitive_internal_coordinates
<Conformation, Covalent_structure>                                                        Internal_coordinates;

typedef SBL::CSB::T_Polypeptide_chain_representation <Particle_traits, Covalent_structure, Conformation>   Polypeptide_chain_representation;

typedef SBL::CSB::T_Protein_representation<Polypeptide_chain_representation>               Protein_representation;

typedef SBL::IO::T_Protein_representation_loader<Protein_representation>           Protein_loader;


void parse_command_line(int argc, char *argv[], Protein_loader& protein_loader, std::string& pdb_file_list, int& min, int& max)
{
  boost::program_options::options_description description("Options");

  bool help = false;
  
  description.add_options()
    ("help,h", boost::program_options::bool_switch(&help)->implicit_value(true)->default_value(false), "Print this help message");
  description.add(protein_loader.add_options());
  description.add_options()
    ("conformations", boost::program_options::value<std::string>(&pdb_file_list), "Text file listing PDB files from which conformations are loaded")
    ("min-range", boost::program_options::value<int>(&min), "When specifying conformations, specify the min range of residues on which Ramachandran plot is performed for each loaded chain")
    ("max-range", boost::program_options::value<int>(&max), "When specifying conformations, specify the max range of residues on which Ramachandran plot is performed for each loaded chain");
  
  boost::program_options::variables_map vm; 
  boost::program_options::store(boost::program_options::parse_command_line(argc, argv, description), vm);
  boost::program_options::notify(vm);

  if(argc == 1 || help)
    {
      std::cout << description << std::endl;
      exit(EXIT_SUCCESS);
    }
}

void ramachandran(Polypeptide_chain_representation& P, int min, int max){
  std::ostringstream oss;
  if(max > 0)
    oss << "ramachandran_" << P.get_chain_id() << "_" << min << "_" << max;
  else if(min > 1)
    oss << "ramachandran_" << P.get_chain_id() << "_" << min;
  else
    oss << "ramachandran_" << P.get_chain_id();
  oss << ".txt";
  std::ofstream out(oss.str().c_str());
  Polypeptide_chain_representation::Psi_iterator it = P.psi_angles_begin();
  Polypeptide_chain_representation::Phi_iterator jt = P.phi_angles_begin();
  for(; it != P.psi_angles_end() && jt != P.phi_angles_end(); it++, jt++)
    out << (*jt).get_dihedral_angle() << " " << (*it).get_dihedral_angle() << std::endl;
  out.close();
}

template <class InputIterator>
void ramachandran(Polypeptide_chain_representation& P, InputIterator begin, InputIterator end, int min, int max){

  std::ostringstream oss;
  if(max > 0)
    oss << "ramachandran_" << P.get_chain_id() << "_" << min << "_" << max;
  else if(min > 1)
    oss << "ramachandran_" << P.get_chain_id() << "_" << min;
  else
    oss << "ramachandran_" << P.get_chain_id();
  oss << ".txt";
  std::ofstream out(oss.str().c_str());
  for(InputIterator it = begin; it != end; it++)
    {
      P.set_conformation(*it);
      Polypeptide_chain_representation::Psi_iterator kt = P.psi_angles_begin();
      Polypeptide_chain_representation::Phi_iterator jt = P.phi_angles_begin();
      for(; kt != P.psi_angles_end() && jt != P.phi_angles_end(); kt++, jt++)
	out << (*jt).get_dihedral_angle() << " " << (*kt).get_dihedral_angle() << std::endl;
    }
  out.close();
}
  
int main(int argv, char** argc){
  
  Protein_loader protein_loader;
  std::string pdb_file_list;
  int min = 1, max = -1;
  parse_command_line(argv, argc, protein_loader, pdb_file_list, min, max);
  bool b = protein_loader.load(true, std::cout);
  if(!b)
    return -1;

  Protein_representation& prot = *(protein_loader.get_protein_representations()[0]);

  if(pdb_file_list.compare("") == 0)
    for(Protein_representation::Polypeptide_chains_iterator
	  it = prot.chains_begin(); it != prot.chains_end(); it++)
      ramachandran(it->second, min, max);
  else
    {


      Conformations_loader cl;
      typename Conformations_loader::Molecular_system_loader& cl_msl = cl.get_molecular_system_loader();
      typename Protein_loader::Molecular_covalent_structure_loader& pl_mcsl = protein_loader.get_molecular_covalent_structure_loader();
      cl_msl.set_loaded_file_paths(SBL::IO::path_file_to_paths(pdb_file_list));
      cl_msl.set_loaded_water(pl_mcsl.get_loaded_water());
      cl_msl.set_loaded_hydrogens(false);
      cl_msl.set_loaded_occupancy_mode(pl_mcsl.get_loaded_occupancy_mode());
      cl_msl.set_loaded_chains(pl_mcsl.get_loaded_chains());

  
      b = cl.load(true, std::cout);
      if(!b) { return -1; }

      for(Protein_representation::Polypeptide_chains_iterator
	    it = prot.chains_begin(); it != prot.chains_end(); it++)
	ramachandran(it->second, cl.get_conformations()[0].begin(), cl.get_conformations()[0].end(), min, max);
    }

  return 0;

}

