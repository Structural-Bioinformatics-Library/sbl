#pragma once

/**
   \file Molecular_covalent_structure_builder_for_biomolecules.hpp
   \brief Builds a covalent structure from a given molecular model.
   \author Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> : 

   <b>External Dependency list</b> : 

*/

#include <list>
#include <map>

#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_proteins.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_nucleic_acids.hpp>

namespace SBL {
  namespace CSB {


    
    template <class CovStructBuilderForProteins, class CovStructBuilderForNucleicAcids>
    class T_Molecular_covalent_structure_builder_for_biomolecules
    {
    public:
      typedef CovStructBuilderForProteins     MCS_builder_for_proteins;
      typedef CovStructBuilderForNucleicAcids MCS_builder_for_nucleic_acids;
      
      typedef typename MCS_builder_for_proteins::Molecular_covalent_structure Molecular_covalent_structure;
      // Molecular_covalent_structure_ Molecular_covalent_structure; // used to be a template param
      
    private:
      typedef T_Molecular_covalent_structure_builder_for_biomolecules<CovStructBuilderForProteins,CovStructBuilderForNucleicAcids> Self;
      typedef typename Molecular_covalent_structure::Particle_info Particle_info;
      typedef typename Particle_info::Particle_traits::Molecular_system::Model MS_model;
      typedef T_Particle_info_traits<Particle_info> Particle_info_traits;
      typedef typename Particle_info_traits::Aliases Particle_info_aliases;
      typedef typename Particle_info_traits::Builder Particle_info_builder;
      typedef typename Molecular_covalent_structure::Particle_rep Particle_rep;
      
    private:
      MS_model* m_model;
      bool m_allow_incomplete_chains;
      unsigned m_coarse_level;
      bool m_residue_natural;
      bool m_residue_unknown;
      Particle_info_builder m_info_builder;
      MCS_builder_for_proteins      m_builder_prot;
      MCS_builder_for_nucleic_acids m_builder_na;
      MCS_type m_build_type;
      
    private:
      template <class Residue_info>
      bool  make_residues(const std::vector<Residue_info>& residue_infos, Molecular_covalent_structure& S) const;

      template <class Residue_info>
      Particle_rep make_atom(const Residue_info& residue_info, Molecular_covalent_structure& S, const std::string& atom_name, int ter = 0) const{
	int res_id = residue_info.seqnum;
	char ins_code = residue_info.inscode == "" ? ' ' : residue_info.inscode[0];
	const std::string& residue_name = residue_info.name;
	char chain_name = residue_info.chain_name[0];
	return S.add_particle(this->m_info_builder(S, chain_name, res_id, ins_code, residue_name, atom_name, ter));
      }

    public:
      
      T_Molecular_covalent_structure_builder_for_biomolecules(MS_model* model=nullptr, unsigned coarse_level = 0, bool allow_incomplete_chains=false, bool residue_natural=true, bool residue_unknown=false) :
  m_model(model),
	m_allow_incomplete_chains(allow_incomplete_chains),
	m_coarse_level(coarse_level),
  m_residue_natural(residue_natural),
  m_residue_unknown(residue_unknown),
	m_builder_prot(model, coarse_level, allow_incomplete_chains, residue_natural, residue_unknown),
	m_builder_na(model, coarse_level, allow_incomplete_chains, residue_natural, residue_unknown) {}
      
      template <class Residue_info>
      bool operator()(const std::map<std::string, std::vector<Residue_info>>& sys_res_ids, Molecular_covalent_structure& S); //  const;

     //! Adds a water molecule to the covalent structure and returns
      //! the oxygen / HOH particle.
      template <class Residue_info>
      inline Particle_rep add_water(const Residue_info& residue_info, Molecular_covalent_structure& S) const{
	Particle_rep o = this->make_atom(residue_info, S, "O");
	if(this->m_coarse_level < 1) {
	  Particle_rep h1 = this->make_atom(residue_info, S, "H1"), h2 = this->make_atom(residue_info, S, "H2");
	  S.add_bond(o, h1); S.add_bond(o, h2);
	}
	return o;
      }

      MCS_type get_type() const{ return m_build_type;}

    };//end class T_Molecular_covalent_structure_builder_for_biomolecules
          

// Public functions
//i===============================================================================
    template <class CovStructBuilderForProteins, class CovStructBuilderForNucleicAcids>
    template <class Residue_info>
    bool     T_Molecular_covalent_structure_builder_for_biomolecules<CovStructBuilderForProteins,CovStructBuilderForNucleicAcids>::
    operator()(const std::map<std::string, std::vector<Residue_info>>& chain_residue_info, Molecular_covalent_structure& S) { 

      // The residues are created and linked chain by chain
      // Returns true if all chains are sucessfully created, false otherwise
     // residue_infos is  pair (string, std::vector<Residue_info>)
      // Processes stretches of residues, each defining a chain
      bool b = true;
      for(auto& residue_infos : chain_residue_info) {
	char chainid = (residue_infos.second)[0].chain_name[0]; // chain_name is a std::string

	// decide (protein, DNA, RNA) and call the proper constructor
	unsigned num_chars = (residue_infos.second)[0].name.length();

	// Note: Further distinction between RNA and DNA is made in the nucleic_acid chain builder
	bool b_tmp;
	if (num_chars == 3) 
	  {m_build_type = BUILD_PROTEIN; S.record_type(chainid, BUILD_PROTEIN); }
	else if (num_chars == 1 || num_chars == 2)
	  {m_build_type = BUILD_NA; S.record_type(chainid, BUILD_NA); }
	
	// NB: the following creates the topology, but does not embed particles
	// See function  make_covalent_structure_conformation_mapping(model, mcs)
	// from Molecular_covalent_structure_loader
	b_tmp = this->make_residues(residue_infos.second, S);
	
        if (!b_tmp)           b = false;
      }//end chains

      return b;
    }
      

// Private functions
//i===============================================================================

  template <class CovStructBuilderForProteins, class CovStructBuilderForNucleicAcids>
    template <class Residue_info>
    bool     T_Molecular_covalent_structure_builder_for_biomolecules<CovStructBuilderForProteins,CovStructBuilderForNucleicAcids>::
    make_residues(const std::vector<Residue_info>& residue_infos, Molecular_covalent_structure& S) const {
      // HYPOTHESIS: Residues from the seqres can't be water (HOH)

      // If an empty vector was provided, it is deemed an error
      if (residue_infos.empty()) { return false; }

      bool are_residues_valid = true;
      bool is_chain_complete = true;
      bool b = true;

      // decide: protein, DNA, RNA
      unsigned num_chars = residue_infos[0].name.length();
      
      // IMPROVEMENT: If there is a single residue, it should be treated as a special case (first and last residue)
      // IMPROVEMENT: For now, it is treated only as a first residue
      if (residue_infos.size() == 1) {
        b = true;

	    (m_build_type == BUILD_PROTEIN) ? 
	      m_builder_prot.make_first_residue(residue_infos[0], S, b) : 
	      m_builder_na.make_first_residue(residue_infos[0], S, b);
	
        if (!b) {
          std::cerr << "Residue with id " << residue_infos[0].seqid << " on chain " << residue_infos[0].chain_name << " could not be properly built." << std::endl;
          std::cerr << "Chain " << residue_infos[0].chain_name << " could not be built because of invalid residues." << std::endl;
          return false;
        }
        return true;
      }

      int seqid = residue_infos[0].seqid;

      //auto bb = this->make_first_residue(residue_infos[0], S, b);
      auto bb = (m_build_type == BUILD_PROTEIN) ? 
	  m_builder_prot.make_first_residue(residue_infos[0], S, b) : 
	  m_builder_na.make_first_residue(residue_infos[0], S, b);
      
      if (!b) {
        std::cerr << "Residue with id " << residue_infos[0].seqid << " on chain " << residue_infos[0].chain_name << " could not be properly built." << std::endl;
        are_residues_valid = false;
      }

      // iterate over interior residues
      auto residue_info_it = ++residue_infos.begin();
      auto last_residue_info_it = --residue_infos.end();
      std::pair<Particle_rep, Particle_rep>  new_bb;
      while (residue_info_it != last_residue_info_it) {
        int new_seqid = residue_info_it->seqid;
        b = true;

	// new_bb = this->make_residue((*residue_info_it), S, b);
	new_bb = (m_build_type == BUILD_PROTEIN) ? 
	  m_builder_prot.make_residue(*residue_info_it, S, b) : 
	  m_builder_na.make_residue(*residue_info_it, S, b);
        if (!b) {
          std::cerr << "Residue with seq id " << residue_infos[0].seqid << " on chain " << residue_infos[0].chain_name << " could not be properly built." << std::endl;
          are_residues_valid = false;
        }
        // Check that the residue id follows previous residue id to add a bond
        // TODO: It should be checked on an additional field (the always increasing residue id) but first, one need to make sure that for a missing residue (not a deleted residue wrt inscode policy) there is a missing number
        if (new_seqid == seqid + 1) {
          S.add_bond(bb.second, new_bb.first);
        } else {
          std::cerr << "Missing residue number " << new_seqid << " on chain " << residue_info_it->chain_name << "." << std::endl;
          is_chain_complete = false;
        }

        seqid = new_seqid;
        bb = new_bb;
        ++residue_info_it;
      }//end loop interior residues

      // new_bb = this->make_last_residue(*last_residue_info_it, S, b);
      b = true;
      new_bb = (m_build_type == BUILD_PROTEIN) ?
	  m_builder_prot.make_last_residue(*last_residue_info_it, S, b) :
	  m_builder_na.make_last_residue(*last_residue_info_it, S, b);
      if (!b) {
        std::cerr << "Residue with id " << last_residue_info_it->seqid << " on chain " << last_residue_info_it->chain_name << " could not be properly built." << std::endl;
        std::cerr << "Warning: residue " << last_residue_info_it->name << " is the last residue of chain " << last_residue_info_it->chain_name
                  << " (e.g. a hetero group with the identifier of the chain, loaded with --hetatoms): the chain is not built."
                  << " Do not load the hetero-atoms: encoded as UNK (--residue-unknown), it would be a residue of the chain." << std::endl;
        are_residues_valid = false;
      }

      int new_seqid = last_residue_info_it->seqid;
      if (new_seqid == seqid + 1) {
        S.add_bond(bb.second, new_bb.first);
      } else {
        std::cerr << "Missing residue number " << residue_info_it->seqid << " on chain " << residue_info_it->chain_name << "." << std::endl;
        is_chain_complete = false;
      }

      if (!are_residues_valid) {
        std::cerr << "Chain " << residue_info_it->chain_name << " could not be built because of invalid residues." << std::endl;
        return false;
      }

      if (!is_chain_complete && !m_allow_incomplete_chains) {
        std::cerr << "Chain " << residue_info_it->chain_name << " could not be built because of missing residues." << std::endl;
        return false;
      }

      return true;
    }



  }//end namespace CSB
}//end namespace SBL
