#pragma once

/**
   \file Molecular_covalent_structure_builder_generic.hpp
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

namespace SBL {
  namespace CSB {

   // nb : SpecializedCSBuilder  .make_first_residue() make_residue() make_last_residue()
    template <class Molecular_covalent_structure_, class SpecializedCSBuilder>
    class T_Molecular_covalent_structure_builder_generic
    {
    public:
      typedef SpecializedCSBuilder Specialized_cov_struct_builder;
      typedef Molecular_covalent_structure_ Molecular_covalent_structure;
    private:
      typedef T_Molecular_covalent_structure_builder_generic<Molecular_covalent_structure_, SpecializedCSBuilder> Self;
      typedef typename Molecular_covalent_structure::Particle_info Particle_info;
      typedef typename Particle_info::Particle_traits::Molecular_system::Model MS_model;
      typedef T_Particle_info_traits<Particle_info> Particle_info_traits;
      typedef typename Particle_info_traits::Aliases Particle_info_aliases;
      typedef typename Particle_info_traits::Builder Particle_info_builder;
      typedef typename Molecular_covalent_structure::Particle_rep Particle_rep;
      
    private:

      MS_model* model;
      //Level of coarse graining the structure : 0 for none, 1 for
      //only heavy atoms, 2 for one vertex per residue, 3 martini coarse grain.
      unsigned m_coarse_level = 0;
      // Chain construction returns false if aminoacids ids are not contiguous
      bool m_allow_incomplete_chains = false;
      bool m_residue_natural = true;
      bool m_residue_unknown = false;
      Particle_info_builder m_info_builder;
      Specialized_cov_struct_builder m_cs_builder;
      
    public:
      
      T_Molecular_covalent_structure_builder_generic(MS_model* model=nullptr, unsigned coarse_level = 0, bool allow_incomplete_chains=false, bool residue_natural=true, bool residue_unknown=false) : 
      m_cs_builder(model, coarse_level, allow_incomplete_chains, residue_natural, residue_unknown) {}

      template <class Residue_info>
      bool make_residues(const std::vector<Residue_info>& residue_infos, Molecular_covalent_structure& S) const;

 
    };//end class T_Molecular_covalent_structure_builder_generic

          
// Public functions
//i===============================================================================
    template <class Molecular_covalent_structure, class SpecializedCSBuilder>
    template <class Residue_info>
    bool     T_Molecular_covalent_structure_builder_generic<Molecular_covalent_structure, SpecializedCSBuilder>::
    make_residues(const std::vector<Residue_info>& residue_infos, Molecular_covalent_structure& S) const {
      // HYPOTHESIS: Residues from the seqres can't be water (HOH)

      // If an empty vector was provided, it is deemed an error
      if (residue_infos.empty()) { return false; }

      bool are_residues_valid = true;
      bool is_chain_complete = true;
      bool b = true;

      // Note: PDB RNA residue naming is single letter (A, U,...), DNA is (DA, DT,...)
      // Note: Atom names obtained from https://bmrb.io/referenc/nomenclature/
      // decide: protein, DNA, RNA
      // unsigned num_chars = residue_infos[0].name.length();
      // std::cerr << "xfc debug make_residues " << residue_infos[0].name << " " << num_chars << "\n";
      
      // IMPROVEMENT: If there is a single residue, it should be treated as a special case (first and last residue)
      // IMPROVEMENT: For now, it is treated only as a first residue
      if (residue_infos.size() == 1) {
        b = true;
        this->m_cs_builder.make_first_residue(residue_infos[0], S, b);
        if (!b) {
          std::cerr << "Residue with id " << residue_infos[0].seqid << " on chain " << residue_infos[0].chain_name << " could not be properly built." << std::endl;
          std::cerr << "Chain " << residue_infos[0].chain_name << " could not be built because of invalid residues." << std::endl;
          return false;
        }
        return true;
      }

      int seqid = residue_infos[0].seqid;

      auto bb = this->m_cs_builder.make_first_residue(residue_infos[0], S, b);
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
	new_bb = this->m_cs_builder.make_residue((*residue_info_it), S, b);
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

      b = true;
      new_bb = this->m_cs_builder.make_last_residue(*last_residue_info_it, S, b);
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
