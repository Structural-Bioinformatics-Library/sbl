#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_for_proteins.hpp>
#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
#include <SBL/CSB/Polypeptide_chain_representation.hpp>
#include <SBL/CSB/Protein_representation.hpp>

#include <SBL/CSB/Multiple_sequence_alignment_DS.hpp>

#include <SBL/Models/Atom_with_hierarchical_info_traits.hpp>
#include <SBL/Models/Conformation_traits_vector.hpp>

#include <SBL/IO/Protein_representation_loader.hpp>

#include <SBL/CSB/Multiple_sequence_alignment_DS.hpp>


typedef SBL::Models::T_Atom_with_hierarchical_info_traits<>                               Particle_traits;
typedef typename Particle_traits::Molecular_system                                        Molecular_system;
typedef SBL::CSB::T_Particle_info_for_proteins<Particle_traits>                           Particle_info;
typedef SBL::CSB::T_Particle_info_traits<Particle_info>                                   Particle_info_traits;

typedef SBL::CSB::T_Molecular_covalent_structure<Particle_info>                           Covalent_structure;

typedef std::vector<double>                                                               Conformation;

typedef SBL::CSB::T_Polypeptide_chain_representation <Particle_traits, Covalent_structure, Conformation>   Polypeptide_chain_representation;

typedef SBL::CSB::T_Protein_representation<Polypeptide_chain_representation> Protein_representation;

typedef SBL::IO::T_Protein_representation_loader<Protein_representation> Loader;


typedef SBL::CSB::T_Multiple_sequence_alignment_DS<std::string, SBL::CSB::Residue_one_letter_code, float> MSA;


class Multiple_sequence_alignment_polypeptide_representation
: public MSA
{
protected :
  typedef typename Loader::Polypeptide_chain Polypeptide_representation;

  std::vector<Polypeptide_representation> m_pcr_vec;

public :
  Multiple_sequence_alignment_polypeptide_representation(unsigned n, unsigned m) : MSA(n,m) {}

  Multiple_sequence_alignment_polypeptide_representation() : MSA() {}

  std::string parse_name_line(std::string name_line) override{
    unsigned sep1 = name_line.find(' ');
    std::string pdb_id = name_line.substr(1,sep1-1);
    unsigned sep2 = name_line.find(' ',sep1+1);
    std::string chains = name_line.substr(sep1+1,sep2-sep1-1);
    std::string pdb_path = name_line.substr(sep2+1);

    std::cout << pdb_id << std::endl;
    std::cout << chains << std::endl;
    std::cout << pdb_path << std::endl;
    std::cout << sep1 << std::endl;
    std::cout << sep2 << std::endl;

    Loader loader;
    loader.add_input_pdb_file(pdb_path);
    loader.set_loaded_chains(chains);
    loader.set_loaded_hetatoms(false);
    loader.set_loaded_water(false);
    loader.load();
    m_pcr_vec.push_back(loader.get_protein(0).chains_begin()->second);

    return pdb_id+"_"+chains;
  }

  Polypeptide_representation& get_chain(unsigned chain_index){
    return m_pcr_vec[chain_index];
  }
};