//! \sbl_add_program_to_Applications{sbl-protein-ramachandran.exe, Loads one or more PDB file(s) and prints the Ramachandran plot following the target strategy, Protein_representation}

#include <iostream>
#include <sstream>
#include <iterator>
#include <algorithm>
#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
#include <SBL/CSB/Particle_info_for_proteins.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
#include <SBL/IO/Protein_representation_loader.hpp>
#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
#include <SBL/CSB/Polypeptide_chain_representation.hpp>
#include <SBL/CSB/Protein_representation.hpp>
#include <SBL/Models/Conformation_traits_vector.hpp>
#include <SBL/Models/Conformations_file_loader.hpp>

typedef double FT;
typedef std::vector<FT>                                                                   Conformation;
typedef SBL::Models::T_Conformation_traits<Conformation>                                  Conformation_traits;
typedef SBL::Models::T_Conformations_file_loader<Conformation>                            Conformations_loader;

typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>                               Particle_traits;
typedef typename Particle_traits::Molecular_system                                        Molecular_system;
typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>                           Particle_info;
typedef SBL::CSB::T_Particle_info_traits<Particle_info>                                   Particle_info_traits;

typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                           Covalent_structure;
typedef SBL::CSB::T_Molecular_covalent_structure_builder_for_proteins<Covalent_structure> Covalent_structure_builder;

typedef SBL::CSB::T_Molecular_primitive_internal_coordinates
<Conformation, Covalent_structure>                                                        Internal_coordinates;

typedef SBL::CSB::T_Polypeptide_chain_representation <Particle_traits, Covalent_structure, Conformation>   Polypeptide_chain_representation;

typedef SBL::CSB::T_Protein_representation<Polypeptide_chain_representation> Protein_representation;

typedef SBL::IO::T_Protein_representation_loader
<Protein_representation, Covalent_structure_builder>           Protein_loader;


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
 int max_resid = 0;
 for(Polypeptide_chain_representation::Residues_iterator it = P.residues_begin(); it != P.residues_end(); it++)
   if((*it).residue_sequence_number() > max_resid)
     max_resid = (*it).residue_sequence_number();
for(Polypeptide_chain_representation::Residues_iterator it = P.residues_begin(); it != P.residues_end(); it++)
  if((*it).residue_sequence_number() > 1 &&
     (*it).residue_sequence_number() + 1 < max_resid &&
     (*it).residue_sequence_number() >= min && (max < 0 || (*it).residue_sequence_number() <= max))
    out << P.get_phi_angle(*it) << " " << P.get_psi_angle(*it) << std::endl;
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
 int max_resid = 0;
 for(Polypeptide_chain_representation::Residues_iterator it = P.residues_begin(); it != P.residues_end(); it++)
   if((*it).residue_sequence_number() > max_resid)
     max_resid = (*it).residue_sequence_number();
std::ofstream out(oss.str().c_str());
for(InputIterator it = begin; it != end; it++)
  {
P.set_conformation(*it);
for(Polypeptide_chain_representation::Residues_iterator jt = P.residues_begin(); jt != P.residues_end(); jt++)
  if((*jt).residue_sequence_number() > 1 &&
     (*jt).residue_sequence_number() + 1 <  max_resid &&
     (*jt).residue_sequence_number() >= min && (max < 0 || (*jt).residue_sequence_number() <= max))
  out << P.get_phi_angle(*jt) << " " << P.get_psi_angle(*jt) << std::endl;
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

  Protein_representation& prot = protein_loader.get_protein(0);

if(pdb_file_list.compare("") == 0)
  for(Protein_representation::Polypeptide_chains_iterator
	it = prot.chains_begin(); it != prot.chains_end(); it++)
    ramachandran(it->second, min, max);
 else
   {

Conformations_loader conf_loader;
conf_loader.add_input_pdb_file_name(pdb_file_list);
conf_loader.set_loaded_water(protein_loader.is_loaded_water());
conf_loader.set_loaded_hydrogen(false);
conf_loader.set_occupancy_policy(protein_loader.get_occupancy_factor());
conf_loader.set_model_number(protein_loader.get_model_number());
conf_loader.set_loaded_chains(protein_loader.get_loaded_chains());

  
b = conf_loader.load(true, std::cout);
if(!b)
  return -1;


for(Protein_representation::Polypeptide_chains_iterator
it = prot.chains_begin(); it != prot.chains_end(); it++)
  ramachandran(it->second, conf_loader.get_geometric_model_ensemble().begin(), conf_loader.get_geometric_model_ensemble().end(), min, max);
}

  return 0;

}

