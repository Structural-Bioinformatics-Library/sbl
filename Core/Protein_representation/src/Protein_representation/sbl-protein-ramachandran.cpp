//! \sbl_add_program_to_Applications{sbl-protein-ramachandran.exe, Loads one or more PDB file(s) and prints the Ramachandran plot following the target strategy, Protein_representation}

#include <iostream>
#include <sstream>
#include <iterator>
#include <algorithm>

#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>

/*
#include <SBL/CSB/Particle_info_proteins.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
*/


// From Atom to Protein
#include <SBL/CSB/Protein_representation_instantiations.hpp>

typedef SBL::CSB::Protein_representation_HIT                                   Protein_representation;
typedef SBL::CSB::Protein_loader_HIT                                           Protein_loader;

typedef typename Protein_representation::Molecular_system                      Molecular_system;
typedef typename Protein_representation::Polypeptide_chain                     Polypeptide_chain;
typedef typename Protein_representation::Conformation_type                     Conformation;

typedef typename Molecular_system::Residue                                     Residue;
typedef typename Molecular_system::Secondary_structure_element                 SSE;
typedef typename Molecular_system::Model                                       Molecular_model;

typedef typename Polypeptide_chain::Residue Residue;
typedef typename Polypeptide_chain::Particle_traits                            Particle_traits;
typedef typename Polypeptide_chain::Molecular_covalent_structure               Covalent_structure;

typedef typename Covalent_structure::Particles_iterator                        Particles_iterator;

typedef typename Particle_traits::Particle_type                                Atom;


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

void ramachandran(Polypeptide_chain& P, int min, int max){
  std::ostringstream oss;
  if(max > 0)         oss << "ramachandran_" << P.get_chain_id() << "_" << min << "_" << max;
  else if(min > 1)    oss << "ramachandran_" << P.get_chain_id() << "_" << min;
  else                oss << "ramachandran_" << P.get_chain_id();
  oss << ".txt";
  std::ofstream out(oss.str().c_str());
  Polypeptide_chain::Psi_iterator it = P.psi_angles_begin();
  Polypeptide_chain::Phi_iterator jt = P.phi_angles_begin();
  for(; it != P.psi_angles_end() && jt != P.phi_angles_end(); it++, jt++)
    out << (*jt).get_dihedral_angle() << " " << (*it).get_dihedral_angle() << std::endl;
  out.close();
}

template <class InputIterator>
void ramachandran(Polypeptide_chain& P, InputIterator begin, InputIterator end, int min, int max){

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
      Polypeptide_chain::Psi_iterator kt = P.psi_angles_begin();
      Polypeptide_chain::Phi_iterator jt = P.phi_angles_begin();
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
      std::cerr << "Conformations loader: to be brought back\n";
     /* 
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
     */
    }

  return 0;

}

