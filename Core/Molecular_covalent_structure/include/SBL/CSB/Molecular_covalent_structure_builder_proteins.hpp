#pragma once

/**
   \file Molecular_covalent_structure_builder_for_proteins.hpp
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
#include <boost/format.hpp>
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#include <SBL/CSB/Molecular_covalent_structure_builder_generic.hpp>

namespace SBL {
  namespace CSB {

    template <class Molecular_covalent_structure_>
    class T_Molecular_covalent_structure_builder_for_proteins
    {
    public:
      typedef Molecular_covalent_structure_ Molecular_covalent_structure;
    private:
      typedef T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure_> Self;
      typedef typename Molecular_covalent_structure::Particle_info Particle_info;
      typedef typename Particle_info::Particle_traits::Molecular_system::Model MS_model;
      typedef T_Particle_info_traits<Particle_info> Particle_info_traits;
      typedef typename Particle_info_traits::Aliases Particle_info_aliases;
      typedef typename Particle_info_traits::Builder Particle_info_builder;
      typedef typename Molecular_covalent_structure::Particle_rep Particle_rep;
      
    private:

      MS_model* m_model;
      //Level of coarse graining the structure : 0 for none, 1 for
      //only heavy atoms, 2 for one vertex per residue, 3 martini coarse grain.
      unsigned m_coarse_level = 0;
      // Chain construction returns false if aminoacids ids are not contiguous
      bool m_allow_incomplete_chains = false;
      bool m_residue_natural = true;
      bool m_residue_unknown = false;
      Particle_info_builder m_info_builder;

    private:       
      template <class Residue_info>
      Particle_rep make_atom(const Residue_info& residue_info, Molecular_covalent_structure& S, const std::string& atom_name, int ter = 0) const;    
      
      // Specialized functions
      // NB: the pair bb stands for the pair of particle_rep in the current unit, to be glued to 
      // preceeding and next units in the globral covalent structure -- if any.
      template <class Residue_info>
      std::pair<Particle_rep, Particle_rep>
      make_backbone_unit(const Residue_info& residue_info, Molecular_covalent_structure& S, Particle_rep& anchor, int ter = 0) const;

      template <class Residue_info>
      bool make_sidechain(const Residue_info& residue_info, Molecular_covalent_structure& S, Particle_rep anchor, int ter, bool& b) const;
      
      template <class Residue>
      inline void make_glycine(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;
            
      template <class Residue>
      inline void make_alanine(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;
      
      template <class Residue>      
      inline void make_serine(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;
      
      template <class Residue>      
      inline void make_threonine(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;
      
      template <class Residue>      
      inline void make_cysteine(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;
      
      template <class Residue>      
      inline void make_valine(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;
      
      template <class Residue>      
      inline void make_leucine(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;
      
      template <class Residue>      
      inline void make_isoleucine(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;
      
      template <class Residue>      
      inline void make_methionine(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;
      
      template <class Residue>      
      inline void make_proline(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;
      
      template <class Residue>      
      inline void make_phenylalanine(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;
      
      template <class Residue>      
      inline void make_tyrosine(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;
      
      template <class Residue>      
      inline void make_tryptophan(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;
      
      template <class Residue>      
      inline void make_aspartic_acid(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;
      
      template <class Residue>      
      inline void make_glutamic_acid(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;
      
      template <class Residue>      
      inline void make_asparagine(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;
      
      template <class Residue>      
      inline void make_glutamine(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;
      
      template <class Residue>      
      inline void make_histidine(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;
      
      template <class Residue>      
      inline void make_lysine(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;
      
      template <class Residue>      
      inline void make_arginine(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;

      template <class Residue>      
      inline void make_selenomethionine(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;

      template <class Residue>      
      inline void make_selenocysteine(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;
 
      template <class Residue>
      inline void make_unknown(Residue& residue, Molecular_covalent_structure& S, Particle_rep anchor, int ter = 0) const;

      template <class Residue>
      inline void convert_residue(Residue& residue) const;

      // Histidine with its protonation state (bug B3). HID, HIE, HIP (Amber names) and HSD, HSE, HSP
      // (CHARMM names) are kept. HIS takes the state given by the protons of the file, HD1 on ND1
      // and HE2 on NE2: HID, HIE or HIP, and HIE without any of them. In coarse representations,
      // where these protons are absent, every histidine is HIS. Other residues are unchanged.
      template <class Residue_info>
      inline Residue_info resolve_histidine(const Residue_info& residue_info) const;
  
    public:
      T_Molecular_covalent_structure_builder_for_proteins(MS_model* model=nullptr, unsigned coarse_level = 0, bool allow_incomplete_chains=false, bool residue_natural=true, bool residue_unknown=false)
	: m_model(model), m_coarse_level(coarse_level), m_allow_incomplete_chains(allow_incomplete_chains), m_residue_natural(residue_natural), m_residue_unknown(residue_unknown) {}

      // The 3 methods required by T_Molecular_covalent_structure_builder_generic
     template <class Residue_info>
      std::pair<Particle_rep, Particle_rep>
      make_first_residue(const Residue_info& residue, Molecular_covalent_structure& S, bool& b) const;

      template <class Residue_info>
      std::pair<Particle_rep, Particle_rep>
      make_residue(const Residue_info& residue_info, Molecular_covalent_structure& S, bool& b) const;

      template <class Residue_info>
      std::pair<Particle_rep, Particle_rep>
      make_last_residue(const Residue_info& residue, Molecular_covalent_structure& S, bool& b) const;
 
   };//end class T_Molecular_covalent_structure_builder_for_proteins

// Public functions          
//i===============================================================================
    template <class Molecular_covalent_structure>
    template <class Residue_info>
    std::pair<typename T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::Particle_rep, typename T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::Particle_rep>
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_first_residue(const Residue_info& input_residue_info, Molecular_covalent_structure& S, bool& b) const {
      const Residue_info residue_info = this->resolve_histidine(input_residue_info);
      //Special case when the first residue is ACE in atomic representation (with or without hydrogens)
      if(this->m_coarse_level < 2 && residue_info.name == "ACE") {
        Particle_rep ch3 = this->make_atom(residue_info, S, "CH3");
        Particle_rep c = this->make_atom(residue_info, S, "C");
        Particle_rep o = this->make_atom(residue_info, S, "O");
        S.add_bond(ch3, c);
        S.add_bond(c, o, Molecular_covalent_structure::DOUBLE_BOND);

        if(this->m_coarse_level == 0) {
          Particle_rep hh1 = this->make_atom(residue_info, S, "HH31");
          Particle_rep hh2 = this->make_atom(residue_info, S, "HH32");
          Particle_rep hh3 = this->make_atom(residue_info, S, "HH33");
          S.add_bond(ch3, hh1);
          S.add_bond(ch3, hh2);
          S.add_bond(ch3, hh3);
        }

        return std::make_pair(ch3, c);
      }

      Particle_rep c_alpha;
      std::pair<Particle_rep, Particle_rep> bb = this->make_backbone_unit(residue_info, S, c_alpha, 1);

      Particle_rep oxygen = this->make_atom(residue_info, S, "O", 1);
      S.add_bond(bb.second, oxygen, Molecular_covalent_structure::DOUBLE_BOND);

      if (this->m_coarse_level < 1) {
        // Hydrogens (H1 H2) are added on the nitrogen atom (p.second.first), it cannot be assumed that H3 is present (N ionised) with seqres only, therefore ionisation is handled in a later step (same as with water molecules or embedding)
        if(residue_info.name != "PRO") {
          Particle_rep h1 = this->make_atom(residue_info, S, "H1", 1);
          S.add_bond(bb.first, h1);
        }
        Particle_rep h2 = this->make_atom(residue_info, S, "H2", 1);
        S.add_bond(bb.first, h2);
      }

      if(this->m_coarse_level < 2) {
        this->make_sidechain(residue_info, S, c_alpha, 1, b);

        if (!b) { return bb; }

        if(residue_info.name == "PRO") {
          std::pair<bool, Particle_rep> cd = typename Particle_info_traits::Finder()(S, residue_info.chain_name[0], residue_info.seqnum, residue_info.inscode == "" ? ' ' : residue_info.inscode[0], "CD");
          S.add_bond(bb.first, cd.second);
        }
      }

      return bb;
    }

    template <class Molecular_covalent_structure>
    template <class Residue_info>
    std::pair<typename T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::Particle_rep, typename T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::Particle_rep>
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_residue(const Residue_info& input_residue_info, Molecular_covalent_structure& S, bool& b) const {
      const Residue_info residue_info = this->resolve_histidine(input_residue_info);
      Particle_rep c_alpha;
      std::pair<Particle_rep, Particle_rep> bb = this->make_backbone_unit(residue_info, S, c_alpha);

      Particle_rep oxygen = this->make_atom(residue_info, S, "O");
      S.add_bond(bb.second, oxygen, Molecular_covalent_structure::DOUBLE_BOND);

      if (this->m_coarse_level < 1) {
        if (residue_info.name != "PRO") {
          Particle_rep h = this->make_atom(residue_info, S, "H");
          S.add_bond(bb.first, h);
        }
      }

      if(this->m_coarse_level < 2) {
        this->make_sidechain(residue_info, S, c_alpha, 0, b);

        if(!b) { return std::make_pair(c_alpha, c_alpha); }

        if(residue_info.name == "PRO") {
          std::pair<bool, Particle_rep> cd = typename Particle_info_traits::Finder()(S, residue_info.chain_name[0], residue_info.seqnum, residue_info.inscode == "" ? ' ' : residue_info.inscode[0], "CD");
          S.add_bond(bb.first, cd.second);
        }
      }

      return bb;
    }

    template <class Molecular_covalent_structure>
    template <class Residue_info>
    std::pair<typename T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::Particle_rep, typename T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::Particle_rep>
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_last_residue(const Residue_info& input_residue_info, Molecular_covalent_structure& S, bool& b) const {
      const Residue_info residue_info = this->resolve_histidine(input_residue_info);
      //Special case when the last residue is NME in atomic representation (with or without hydrogens)
      if(this->m_coarse_level < 2 && residue_info.name == "NME") {

        Particle_rep n = this->make_atom(residue_info, S, "N");
        Particle_rep ch3 = this->make_atom(residue_info, S, "CH3");
        S.add_bond(n, ch3);

        if(this->m_coarse_level == 0) {
          Particle_rep h = this->make_atom(residue_info, S, "H");
          Particle_rep hh1 = this->make_atom(residue_info, S, "HH31");
          Particle_rep hh2 = this->make_atom(residue_info, S, "HH32");
          Particle_rep hh3 = this->make_atom(residue_info, S, "HH33");
          S.add_bond(n, h);
          S.add_bond(ch3, hh1);
          S.add_bond(ch3, hh2);
          S.add_bond(ch3, hh3);
        }

        return std::make_pair(n, ch3);
      }

      Particle_rep c_alpha;
      std::pair<Particle_rep, Particle_rep> bb = this->make_backbone_unit(residue_info, S, c_alpha, -1);
      if(this->m_coarse_level < 2) {
        // IMPROVEMENT: If the final residue does not have OXT, but OH instead, the OH won't be embedded
        Particle_rep ot1 = this->make_atom(residue_info, S, "O", -1);
        Particle_rep ot2 = this->make_atom(residue_info, S, "OXT", -1);
        S.add_bond(bb.second, ot1, Molecular_covalent_structure::DOUBLE_BOND);
        S.add_bond(bb.second, ot2);

        if(this->m_coarse_level < 1) {
          if(residue_info.name != "PRO") {
            Particle_rep h = this->make_atom(residue_info, S, "H", -1);
            S.add_bond(bb.first, h);
          }
        }
        this->make_sidechain(residue_info, S, c_alpha, -1, b);

        if (!b) { return std::make_pair(c_alpha, c_alpha); }

        if(residue_info.name == "PRO") {
          std::pair<bool, Particle_rep> cd = typename Particle_info_traits::Finder()(S, residue_info.chain_name[0], residue_info.seqnum, residue_info.inscode == "" ? ' ' : residue_info.inscode[0], "CD");
          S.add_bond(bb.first, cd.second);
        }
      }
      return bb;
    }


// Private functions          
//i===============================================================================

    // Specialization of the construction of an atom based on the residue ids provided by the sequence of residues only
    template <class Molecular_covalent_structure>
    template <class Residue_info>
    typename T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::Particle_rep
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_atom(const Residue_info& residue_info, Molecular_covalent_structure& S, const std::string& atom_name, int ter) const {
      int res_id = residue_info.seqnum;
      char ins_code = residue_info.inscode == "" ? ' ' : residue_info.inscode[0];
      const std::string& residue_name = residue_info.name;
      char chain_name = residue_info.chain_name[0];
      Particle_info pi = this->m_info_builder(S, chain_name, res_id, ins_code, residue_name, atom_name, ter);
      return S.add_particle(pi);
    }


    template <class Molecular_covalent_structure>
    template <class Residue_info>
    std::pair<typename T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::Particle_rep, typename T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::Particle_rep>
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_backbone_unit(const Residue_info& residue_info, Molecular_covalent_structure& S, Particle_rep& c_alpha, int ter) const {

      if(this->m_coarse_level > 1) {
        c_alpha = this->make_atom(residue_info, S, "CA");
        return std::make_pair(c_alpha, c_alpha);
      }

      std::string resname = residue_info.name;

      Particle_rep nitrogen = this->make_atom(residue_info, S, "N", ter);

      c_alpha = this->make_atom(residue_info, S, "CA", ter);

      Particle_rep carbon = this->make_atom(residue_info, S, "C", ter);

      S.add_bond(nitrogen, c_alpha);
      S.add_bond(c_alpha, carbon);

      return std::make_pair(nitrogen, carbon);
    }


 
    template <class Molecular_covalent_structure>
    template <class Residue_info>
    bool
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_sidechain(const Residue_info& residue_info, Molecular_covalent_structure& S, Particle_rep anchor, int ter, bool& b) const {
      std::string residue_name = residue_info.name;

      if (residue_name == "GLY") { this->make_glycine(residue_info, S, anchor, ter); }
      else if (residue_name == "ALA") { this->make_alanine(residue_info, S, anchor, ter); }
      else if (residue_name == "SER") { this->make_serine(residue_info, S, anchor, ter); }
      else if (residue_name == "THR") { this->make_threonine(residue_info, S, anchor, ter); }
      else if (residue_name == "CYS") { this->make_cysteine(residue_info, S, anchor, ter); }
      else if (residue_name == "VAL") { this->make_valine(residue_info, S, anchor, ter); }
      else if (residue_name == "LEU") { this->make_leucine(residue_info, S, anchor, ter); }
      else if (residue_name == "ILE") { this->make_isoleucine(residue_info, S, anchor, ter); }
      else if (residue_name == "MET") { this->make_methionine(residue_info, S, anchor, ter); }
      else if (residue_name == "PRO") { this->make_proline(residue_info, S, anchor, ter); }
      else if (residue_name == "PHE") { this->make_phenylalanine(residue_info, S, anchor, ter); }
      else if (residue_name == "TYR") { this->make_tyrosine(residue_info, S, anchor, ter); }
      else if (residue_name == "TRP") { this->make_tryptophan(residue_info, S, anchor, ter);}
      else if (residue_name == "ASP") { this->make_aspartic_acid(residue_info, S, anchor, ter); }
      else if (residue_name == "GLU") { this->make_glutamic_acid(residue_info, S, anchor, ter); }
      else if (residue_name == "ASN") { this->make_asparagine(residue_info, S, anchor, ter); }
      else if (residue_name == "GLN") { this->make_glutamine(residue_info, S, anchor, ter); }
      else if (residue_name == "HIS" || residue_name == "HID" || residue_name == "HIE" ||
               residue_name == "HIP" || residue_name == "HSD" || residue_name == "HSE" ||
               residue_name == "HSP")
      {
        this->make_histidine(residue_info, S, anchor, ter);
      }
      else if (residue_name == "LYS") { this->make_lysine(residue_info, S, anchor, ter); }
      else if (residue_name == "ARG") { this->make_arginine(residue_info, S, anchor, ter); }
      // Special residues below
      else{ 
        // If the special residues incorporated for labeling purposes have been converted to their natural equivalent in the covalent structure
        // Then we need to convert them in the molecular system 
        if (m_residue_natural) { this->convert_residue(residue_info); }
        
        if (residue_name == "MSE") {
          m_residue_natural ? this->make_methionine(residue_info, S, anchor, ter) : this->make_selenomethionine(residue_info, S, anchor, ter);
        }
        else if (residue_name == "SEC") {
          m_residue_natural ? this->make_cysteine(residue_info, S, anchor, ter) : this->make_selenocysteine(residue_info, S, anchor, ter);
        }
        else {
          //Unknown residue
          if (m_residue_unknown){
            std::cerr << "Error : residue " << residue_name << " number " << residue_info.seqid << " in chain " << residue_info.chain_name << " is not a conventional residue. Replacing with UNK residue." << std::endl;
            this->make_unknown(residue_info, S, anchor, ter);
          }
          else{
            std::cerr << "Error : residue " << residue_name << " number " << residue_info.seqid << " in chain " << residue_info.chain_name << " is not a conventional residue. Aborting the current covalent structure building." << std::endl;
            b = false; // xfc: fixed this serious omission !!!
            return false;
          }
        } 
      }
      // //Case of coarse graining level 2 only
      // else if(residue_name == "ASX" || residue_name == "B")
      //   this->make_asx(residue_info, S, c_alpha, ter);
      // else if(residue_name == "GLX" || residue_name == "Z")
      //   this->make_glx(residue_info, S, c_alpha, ter);
      return true;
    }



    
    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_glycine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      if (this->m_coarse_level > 0) { return; }

      Particle_rep ha1 = this->make_atom(residue, S, "HA2", ter);
      Particle_rep ha2 = this->make_atom(residue, S, "HA3", ter);
      S.add_bond(c_alpha, ha1);
      S.add_bond(c_alpha, ha2);

      return;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_alanine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter) const {
      if (this->m_coarse_level == 3) { return; }

      Particle_rep c_beta = this->make_atom(residue, S, "CB", ter);
      S.add_bond(c_alpha, c_beta);
      
      if(this->m_coarse_level > 0) { return; }

      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB1", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hb3 = this->make_atom(residue, S, "HB3", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(c_beta, hb3);

      return;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_serine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      if (this->m_coarse_level == 3) {
        Particle_rep p1 = this->make_atom(residue, S, "P1-SER-1");
        S.add_bond(c_alpha, p1);
        return;
      }
      
      Particle_rep c_beta = this->make_atom(residue, S, "CB", ter);
      Particle_rep o_gamma = this->make_atom(residue, S, "OG", ter);
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, o_gamma);
      
      if (this->m_coarse_level > 0) { return; }

      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB3", ter);
      Particle_rep hg = this->make_atom(residue, S, "HG", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(o_gamma, hg);
      return;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_threonine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      if(this->m_coarse_level == 3)
      {
        Particle_rep p1 = this->make_atom(residue, S, "P1-THR-1");
        S.add_bond(c_alpha, p1);
        return;
      }

      Particle_rep c_beta = this->make_atom(residue, S, "CB", ter);
      Particle_rep c_gamma_2 = this->make_atom(residue, S, "CG2", ter);
      Particle_rep o_gamma_1 = this->make_atom(residue, S, "OG1", ter);
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma_2);
      S.add_bond(c_beta, o_gamma_1);
      if(this->m_coarse_level > 0)
        return;
      
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb = this->make_atom(residue, S, "HB", ter);
      Particle_rep hg21 = this->make_atom(residue, S, "HG21", ter);
      Particle_rep hg22 = this->make_atom(residue, S, "HG22", ter);
      Particle_rep hg23 = this->make_atom(residue, S, "HG23", ter);
      Particle_rep hg1 = this->make_atom(residue, S, "HG1", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb);
      S.add_bond(c_gamma_2, hg21);
      S.add_bond(c_gamma_2, hg22);
      S.add_bond(c_gamma_2, hg23);
      S.add_bond(o_gamma_1, hg1);
      return;
    }

    template <class Molecular_covalent_structure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_cysteine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      if(this->m_coarse_level == 3)
      {
        Particle_rep p1 = this->make_atom(residue, S, "C5-CYS-1");
        S.add_bond(c_alpha, p1);
        return;
      }
      
      Particle_rep c_beta = this->make_atom(residue, S, "CB", ter);
      Particle_rep s_gamma = this->make_atom(residue, S, "SG", ter);
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, s_gamma);
      
      if(this->m_coarse_level > 0)
        return;
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB3", ter);
      Particle_rep hg = this->make_atom(residue, S, "HG", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(s_gamma, hg);
      return;
    }

    template <class Molecular_covalent_structure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_selenocysteine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      if(this->m_coarse_level == 3)
      {
        Particle_rep p1 = this->make_atom(residue, S, "C5-CYS-1");
        S.add_bond(c_alpha, p1);
        return;
      }
      
      Particle_rep c_beta = this->make_atom(residue, S, "CB", ter);
      Particle_rep selenium = this->make_atom(residue, S, "SE", ter);
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, selenium);
      
      if(this->m_coarse_level > 0)
        return;
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB3", ter);
      Particle_rep hg = this->make_atom(residue, S, "HG", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(selenium, hg);
      return;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_valine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      if(this->m_coarse_level == 3)
      {
        Particle_rep p1 = this->make_atom(residue, S, "C2-VAL-1");
        S.add_bond(c_alpha, p1);
        return;
      }
      
      Particle_rep c_beta = this->make_atom(residue, S, "CB", ter);
      Particle_rep c_gamma_1 = this->make_atom(residue, S, "CG1", ter);
      Particle_rep c_gamma_2 = this->make_atom(residue, S, "CG2", ter);
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma_1);
      S.add_bond(c_beta, c_gamma_2);
      
      if(this->m_coarse_level > 0)
        return;
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb = this->make_atom(residue, S, "HB", ter);
      Particle_rep hg11 = this->make_atom(residue, S, "HG11", ter);
      Particle_rep hg12 = this->make_atom(residue, S, "HG12", ter);
      Particle_rep hg13 = this->make_atom(residue, S, "HG13", ter);
      Particle_rep hg21 = this->make_atom(residue, S, "HG21", ter);
      Particle_rep hg22 = this->make_atom(residue, S, "HG22", ter);
      Particle_rep hg23 = this->make_atom(residue, S, "HG23", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb);
      S.add_bond(c_gamma_1, hg11);
      S.add_bond(c_gamma_1, hg12);
      S.add_bond(c_gamma_1, hg13);
      S.add_bond(c_gamma_2, hg21);
      S.add_bond(c_gamma_2, hg22);
      S.add_bond(c_gamma_2, hg23);
      return;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_leucine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      if(this->m_coarse_level == 3)
      {
        Particle_rep p1 = this->make_atom(residue, S, "C1-LEU-1");
        S.add_bond(c_alpha, p1);
        return;
      }
      
      Particle_rep c_beta = this->make_atom(residue, S, "CB", ter);
      Particle_rep c_gamma = this->make_atom(residue, S, "CG", ter);
      Particle_rep c_delta_1 = this->make_atom(residue, S, "CD1", ter);
      Particle_rep c_delta_2 = this->make_atom(residue, S, "CD2", ter);
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, c_delta_1);
      S.add_bond(c_gamma, c_delta_2);
      
      if(this->m_coarse_level > 0)
        return;
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB3", ter);
      Particle_rep hg = this->make_atom(residue, S, "HG", ter);
      Particle_rep hd11 = this->make_atom(residue, S, "HD11", ter);
      Particle_rep hd12 = this->make_atom(residue, S, "HD12", ter);
      Particle_rep hd13 = this->make_atom(residue, S, "HD13", ter);
      Particle_rep hd21 = this->make_atom(residue, S, "HD21", ter);
      Particle_rep hd22 = this->make_atom(residue, S, "HD22", ter);
      Particle_rep hd23 = this->make_atom(residue, S, "HD23", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(c_gamma, hg);
      S.add_bond(c_delta_1, hd11);
      S.add_bond(c_delta_1, hd12);
      S.add_bond(c_delta_1, hd13);
      S.add_bond(c_delta_2, hd21);
      S.add_bond(c_delta_2, hd22);
      S.add_bond(c_delta_2, hd23);

      return;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_isoleucine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      if(this->m_coarse_level == 3)
      {
        Particle_rep p1 = this->make_atom(residue, S, "C1-ISO-1");
        S.add_bond(c_alpha, p1);
        return;
      }
      
      Particle_rep c_beta = this->make_atom(residue, S, "CB", ter);
      Particle_rep c_gamma_2 = this->make_atom(residue, S, "CG2", ter);
      Particle_rep c_gamma_1 = this->make_atom(residue, S, "CG1", ter);
      Particle_rep c_delta = this->make_atom(residue, S, "CD1", ter);
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma_1);
      S.add_bond(c_gamma_1, c_delta);
      S.add_bond(c_beta, c_gamma_2);
      
      if(this->m_coarse_level > 0)
        return;
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb = this->make_atom(residue, S, "HB", ter);
      Particle_rep hg21 = this->make_atom(residue, S, "HG21", ter);
      Particle_rep hg22 = this->make_atom(residue, S, "HG22", ter);
      Particle_rep hg23 = this->make_atom(residue, S, "HG23", ter);
      Particle_rep hg11 = this->make_atom(residue, S, "HG12", ter);
      Particle_rep hg12 = this->make_atom(residue, S, "HG13", ter);
      Particle_rep hd1 = this->make_atom(residue, S, "HD11", ter);
      Particle_rep hd2 = this->make_atom(residue, S, "HD12", ter);
      Particle_rep hd3 = this->make_atom(residue, S, "HD13", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb);
      S.add_bond(c_gamma_1, hg11);
      S.add_bond(c_gamma_1, hg12);
      S.add_bond(c_delta, hd1);
      S.add_bond(c_delta, hd2);
      S.add_bond(c_delta, hd3);
      S.add_bond(c_gamma_2, hg21);
      S.add_bond(c_gamma_2, hg22);
      S.add_bond(c_gamma_2, hg23);

      return;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_methionine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      if(this->m_coarse_level == 3)
      {
        Particle_rep p1 = this->make_atom(residue, S, "C5-MET-1");
        S.add_bond(c_alpha, p1);
        return;
      }
      
      Particle_rep c_beta = this->make_atom(residue, S, "CB", ter);
      Particle_rep c_gamma = this->make_atom(residue, S, "CG", ter);
      Particle_rep s_delta = this->make_atom(residue, S, "SD", ter);
      Particle_rep c_epsilon = this->make_atom(residue, S, "CE", ter);
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, s_delta);
      S.add_bond(s_delta, c_epsilon);
      
      if(this->m_coarse_level > 0)
        return;
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB3", ter);
      Particle_rep hg1 = this->make_atom(residue, S, "HG2", ter);
      Particle_rep hg2 = this->make_atom(residue, S, "HG3", ter);
      Particle_rep he1 = this->make_atom(residue, S, "HE1", ter);
      Particle_rep he2 = this->make_atom(residue, S, "HE2", ter);
      Particle_rep he3 = this->make_atom(residue, S, "HE3", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(c_gamma, hg1);
      S.add_bond(c_gamma, hg2);
      S.add_bond(c_epsilon, he1);
      S.add_bond(c_epsilon, he2);
      S.add_bond(c_epsilon, he3);

      return;
    }


    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_selenomethionine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      if(this->m_coarse_level == 3)
      {
        Particle_rep p1 = this->make_atom(residue, S, "C5-MSE-1");
        S.add_bond(c_alpha, p1);
        return;
      }
      
      Particle_rep c_beta = this->make_atom(residue, S, "CB", ter);
      Particle_rep c_gamma = this->make_atom(residue, S, "CG", ter);
      Particle_rep se_delta = this->make_atom(residue, S, "SE", ter);
      Particle_rep c_epsilon = this->make_atom(residue, S, "CE", ter);
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, se_delta);
      S.add_bond(se_delta, c_epsilon);
      
      if(this->m_coarse_level > 0)
        return;
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB3", ter);
      Particle_rep hg1 = this->make_atom(residue, S, "HG2", ter);
      Particle_rep hg2 = this->make_atom(residue, S, "HG3", ter);
      Particle_rep he1 = this->make_atom(residue, S, "HE1", ter);
      Particle_rep he2 = this->make_atom(residue, S, "HE2", ter);
      Particle_rep he3 = this->make_atom(residue, S, "HE3", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(c_gamma, hg1);
      S.add_bond(c_gamma, hg2);
      S.add_bond(c_epsilon, he1);
      S.add_bond(c_epsilon, he2);
      S.add_bond(c_epsilon, he3);

      return;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_proline(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      if(this->m_coarse_level == 3)
      {
        Particle_rep p1 = this->make_atom(residue, S, "C2-PRO-1");
        S.add_bond(c_alpha, p1);
        return;
      }
      
      Particle_rep c_beta = this->make_atom(residue, S, "CB", ter);
      Particle_rep c_gamma = this->make_atom(residue, S, "CG", ter);
      Particle_rep c_delta = this->make_atom(residue, S, "CD", ter);
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, c_delta);
      
      if(this->m_coarse_level > 0)
        return;
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hb3 = this->make_atom(residue, S, "HB3", ter);
      Particle_rep hg1 = this->make_atom(residue, S, "HG2", ter);
      Particle_rep hg2 = this->make_atom(residue, S, "HG3", ter);
      Particle_rep hd1 = this->make_atom(residue, S, "HD2", ter);
      Particle_rep hd2 = this->make_atom(residue, S, "HD3", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb2);
      S.add_bond(c_beta, hb3);
      S.add_bond(c_gamma, hg1);
      S.add_bond(c_gamma, hg2);
      S.add_bond(c_delta, hd1);
      S.add_bond(c_delta, hd2);

      return;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_phenylalanine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      if(this->m_coarse_level == 3)
      {
        Particle_rep p1 = this->make_atom(residue, S, "SC4-PHE-1");
        Particle_rep p2 = this->make_atom(residue, S, "SC4-PHE-2");
        Particle_rep p3 = this->make_atom(residue, S, "SC4-PHE-3");
        S.add_bond(c_alpha, p1);
        S.add_bond(p1, p2);
        S.add_bond(p1, p3);
        S.add_bond(p2, p3);
        return;
      }
      
      Particle_rep c_beta = this->make_atom(residue, S, "CB", ter);
      Particle_rep c_gamma = this->make_atom(residue, S, "CG", ter);
      Particle_rep c_delta_1 = this->make_atom(residue, S, "CD1", ter);
      Particle_rep c_delta_2 = this->make_atom(residue, S, "CD2", ter);
      Particle_rep c_epsilon_1 = this->make_atom(residue, S, "CE1", ter);
      Particle_rep c_epsilon_2 = this->make_atom(residue, S, "CE2", ter);
      Particle_rep c_zeta = this->make_atom(residue, S, "CZ", ter);
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, c_delta_1, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c_gamma, c_delta_2);
      S.add_bond(c_delta_1, c_epsilon_1);
      S.add_bond(c_delta_2, c_epsilon_2, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c_epsilon_1, c_zeta, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c_epsilon_2, c_zeta);
      
      if(this->m_coarse_level > 0)
        return;
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB3", ter);
      Particle_rep hd1 = this->make_atom(residue, S, "HD1", ter);
      Particle_rep hd2 = this->make_atom(residue, S, "HD2", ter);
      Particle_rep he1 = this->make_atom(residue, S, "HE1", ter);
      Particle_rep he2 = this->make_atom(residue, S, "HE2", ter);
      Particle_rep hz = this->make_atom(residue, S, "HZ", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(c_delta_1, hd1);
      S.add_bond(c_delta_2, hd2);
      S.add_bond(c_epsilon_1, he1);
      S.add_bond(c_epsilon_2, he2);
      S.add_bond(c_zeta, hz);

      return;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>     
    void
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_tyrosine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      if(this->m_coarse_level == 3)
      {
        Particle_rep p1 = this->make_atom(residue, S, "SC4-TYR-1");
        Particle_rep p2 = this->make_atom(residue, S, "SC4-TYR-2");
        Particle_rep p3 = this->make_atom(residue, S, "SP1-TYR-3");
        S.add_bond(c_alpha, p1);
        S.add_bond(p1, p2);
        S.add_bond(p1, p3);
        S.add_bond(p2, p3);
        return;
      }
      
      Particle_rep c_beta = this->make_atom(residue, S, "CB", ter);
      Particle_rep c_gamma = this->make_atom(residue, S, "CG", ter);
      Particle_rep c_delta_1 = this->make_atom(residue, S, "CD1", ter);
      Particle_rep c_delta_2 = this->make_atom(residue, S, "CD2", ter);
      Particle_rep c_epsilon_1 = this->make_atom(residue, S, "CE1", ter);
      Particle_rep c_epsilon_2 = this->make_atom(residue, S, "CE2", ter);
      Particle_rep o_heta = this->make_atom(residue, S, "OH", ter);
      Particle_rep c_zeta = this->make_atom(residue, S, "CZ", ter);
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, c_delta_1, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c_gamma, c_delta_2);
      S.add_bond(c_delta_1, c_epsilon_1);
      S.add_bond(c_delta_2, c_epsilon_2, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c_epsilon_1, c_zeta, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c_epsilon_2, c_zeta);
      S.add_bond(c_zeta, o_heta);
      
      if(this->m_coarse_level > 0)
        return;
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB3", ter);
      Particle_rep hd1 = this->make_atom(residue, S, "HD1", ter);
      Particle_rep hd2 = this->make_atom(residue, S, "HD2", ter);
      Particle_rep hh = this->make_atom(residue, S, "HH", ter);
      Particle_rep he1 = this->make_atom(residue, S, "HE1", ter);
      Particle_rep he2 = this->make_atom(residue, S, "HE2", ter);
      Particle_rep hz = this->make_atom(residue, S, "HZ", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(c_delta_1, hd1);
      S.add_bond(c_delta_2, hd2);
      S.add_bond(c_epsilon_1, he1);
      S.add_bond(c_epsilon_2, he2);
      S.add_bond(o_heta, hh);
      S.add_bond(c_zeta, hz);
      return;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_tryptophan(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      if(this->m_coarse_level == 3)
      {
        Particle_rep p1 = this->make_atom(residue, S, "SC4-TRP-1");
        Particle_rep p2 = this->make_atom(residue, S, "SP1-TRP-2");
        Particle_rep p3 = this->make_atom(residue, S, "SC4-TRP-3");
        Particle_rep p4 = this->make_atom(residue, S, "SC4-TRP-4");
        S.add_bond(c_alpha, p1);
        S.add_bond(p1, p2);
        S.add_bond(p1, p3);
        S.add_bond(p2, p3);
        S.add_bond(p2, p4);
        S.add_bond(p3, p4);
        return;
      }
      
      Particle_rep c_beta = this->make_atom(residue, S, "CB", ter);
      Particle_rep c_gamma = this->make_atom(residue, S, "CG", ter);
      Particle_rep c_delta_1 = this->make_atom(residue, S, "CD1", ter);
      Particle_rep n_epsilon_1 = this->make_atom(residue, S, "NE1", ter);
      Particle_rep c_delta_2 = this->make_atom(residue, S, "CD2", ter);
      Particle_rep c_epsilon_2 = this->make_atom(residue, S, "CE2", ter);
      Particle_rep c_epsilon_3 = this->make_atom(residue, S, "CE3", ter);
      Particle_rep c_zeta_2 = this->make_atom(residue, S, "CZ2", ter);
      Particle_rep c_zeta_3 = this->make_atom(residue, S, "CZ3", ter);
      Particle_rep c_heta_2 = this->make_atom(residue, S, "CH2", ter);
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, c_delta_1, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c_gamma, c_delta_2);
      S.add_bond(c_delta_1, n_epsilon_1);
      S.add_bond(c_delta_2, c_epsilon_2);
      S.add_bond(c_delta_2, c_epsilon_3, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c_epsilon_3, c_zeta_3, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c_epsilon_2, c_zeta_2);
      S.add_bond(c_zeta_2, c_heta_2);
      S.add_bond(c_zeta_3, c_heta_2, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(n_epsilon_1, c_epsilon_2);
      
      if(this->m_coarse_level > 0)
        return;
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hb3 = this->make_atom(residue, S, "HB3", ter);
      Particle_rep hd1 = this->make_atom(residue, S, "HD1", ter);
      Particle_rep he1 = this->make_atom(residue, S, "HE1", ter);
      Particle_rep he3 = this->make_atom(residue, S, "HE3", ter);
      Particle_rep hz2 = this->make_atom(residue, S, "HZ2", ter);
      Particle_rep hz3 = this->make_atom(residue, S, "HZ3", ter);
      Particle_rep hh2 = this->make_atom(residue, S, "HH2", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb2);
      S.add_bond(c_beta, hb3);
      S.add_bond(c_delta_1, hd1);
      S.add_bond(n_epsilon_1, he1);
      S.add_bond(c_epsilon_3, he3);
      S.add_bond(c_zeta_2, hz2);
      S.add_bond(c_zeta_3, hz3);
      S.add_bond(c_heta_2, hh2);

      return;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_aspartic_acid(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      if(this->m_coarse_level == 3)
      {
        Particle_rep p1 = this->make_atom(residue, S, "Qa-ASP-1");
        S.add_bond(c_alpha, p1);
        return;
      }
      
      Particle_rep c_beta = this->make_atom(residue, S, "CB", ter);
      Particle_rep c_gamma = this->make_atom(residue, S, "CG", ter);
      Particle_rep o_delta_1 = this->make_atom(residue, S, "OD1", ter);
      Particle_rep o_delta_2 = this->make_atom(residue, S, "OD2", ter);
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, o_delta_1, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c_gamma, o_delta_2);
      
      if(this->m_coarse_level > 0)
        return;
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB3", ter);
      Particle_rep hd2 = this->make_atom(residue, S, "HD2", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(o_delta_2, hd2);

      return;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_glutamic_acid(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      if(this->m_coarse_level == 3)
      {
        Particle_rep p1 = this->make_atom(residue, S, "Qa-GLU-1");
        S.add_bond(c_alpha, p1);
        return;
      }
      
      Particle_rep c_beta = this->make_atom(residue, S, "CB", ter);
      Particle_rep c_gamma = this->make_atom(residue, S, "CG", ter);
      Particle_rep c_delta = this->make_atom(residue, S, "CD", ter);
      Particle_rep o_epsilon_1 = this->make_atom(residue, S, "OE1", ter);
      Particle_rep o_epsilon_2 = this->make_atom(residue, S, "OE2", ter);
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, c_delta);
      S.add_bond(c_delta, o_epsilon_1, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c_delta, o_epsilon_2);
      
      if(this->m_coarse_level > 0)
        return;
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB3", ter);
      Particle_rep hg1 = this->make_atom(residue, S, "HG2", ter);
      Particle_rep hg2 = this->make_atom(residue, S, "HG3", ter);
      Particle_rep he2 = this->make_atom(residue, S, "HE2", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(c_gamma, hg1);
      S.add_bond(c_gamma, hg2);
      S.add_bond(o_epsilon_2, he2);

      return;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_asparagine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      if(this->m_coarse_level == 3)
      {
        Particle_rep p1 = this->make_atom(residue, S, "P5-ASP-1");
        S.add_bond(c_alpha, p1);
        return;
      }
      
      Particle_rep c_beta = this->make_atom(residue, S, "CB", ter);
      Particle_rep c_gamma = this->make_atom(residue, S, "CG", ter);
      Particle_rep o_delta_1 = this->make_atom(residue, S, "OD1", ter);
      Particle_rep n_delta_2 = this->make_atom(residue, S, "ND2", ter);
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, o_delta_1, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c_gamma, n_delta_2);
      
      if(this->m_coarse_level > 0)
        return;
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB3", ter);
      Particle_rep hd21 = this->make_atom(residue, S, "HD21", ter);
      Particle_rep hd22 = this->make_atom(residue, S, "HD22", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(n_delta_2, hd21);
      S.add_bond(n_delta_2, hd22);

      return;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>      
    void
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_glutamine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      if(this->m_coarse_level == 3)
      {
        Particle_rep p1 = this->make_atom(residue, S, "P4-GLN-1");
        S.add_bond(c_alpha, p1);
        return;
      }
      
      Particle_rep c_beta = this->make_atom(residue, S, "CB", ter);
      Particle_rep c_gamma = this->make_atom(residue, S, "CG", ter);
      Particle_rep c_delta = this->make_atom(residue, S, "CD", ter);
      Particle_rep o_epsilon_1 = this->make_atom(residue, S, "OE1", ter);
      Particle_rep n_epsilon_2 = this->make_atom(residue, S, "NE2", ter);
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, c_delta);
      S.add_bond(c_delta, o_epsilon_1, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c_delta, n_epsilon_2);
      
      if(this->m_coarse_level > 0)
        return;
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB3", ter);
      Particle_rep hg1 = this->make_atom(residue, S, "HG2", ter);
      Particle_rep hg2 = this->make_atom(residue, S, "HG3", ter);
      Particle_rep he21 = this->make_atom(residue, S, "HE21", ter);
      Particle_rep he22 = this->make_atom(residue, S, "HE22", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(c_gamma, hg1);
      S.add_bond(c_gamma, hg2);
      S.add_bond(n_epsilon_2, he21);
      S.add_bond(n_epsilon_2, he22);

      return;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>      
    void
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_histidine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      if(this->m_coarse_level == 3)
      {
        Particle_rep p1 = this->make_atom(residue, S, "SC4-HIS-1");
        Particle_rep p2 = this->make_atom(residue, S, "SP1-HIS-2");
        Particle_rep p3 = this->make_atom(residue, S, "SP1-HIS-3");
        S.add_bond(c_alpha, p1);
        S.add_bond(p1, p2);
        S.add_bond(p1, p3);
        S.add_bond(p2, p3);
        return;
      }
      
      Particle_rep c_beta = this->make_atom(residue, S, "CB", ter);
      Particle_rep c_gamma = this->make_atom(residue, S, "CG", ter);
      Particle_rep n_delta_1 = this->make_atom(residue, S, "ND1", ter);
      Particle_rep c_delta_2 = this->make_atom(residue, S, "CD2", ter);
      Particle_rep c_epsilon_1 = this->make_atom(residue, S, "CE1", ter);
      Particle_rep n_epsilon_2 = this->make_atom(residue, S, "NE2", ter);
      // Protons on the nitrogens of the ring (residue.name is resolved, see resolve_histidine):
      // HD1 for HID / HSD, HE2 for HIE / HSE, both for HIP / HSP
      const bool has_hd1 = residue.name == "HID" || residue.name == "HSD" || residue.name == "HIP" || residue.name == "HSP";
      const bool has_he2 = residue.name == "HIE" || residue.name == "HSE" || residue.name == "HIP" || residue.name == "HSP";

      // Imidazole ring CG-ND1-CE1-NE2-CD2, double bonds of one Kekule structure: CG=CD2, plus
      // CE1=NE2 when ND1 bears the proton (HID), ND1=CE1 otherwise
      const typename Molecular_covalent_structure::Bond_type single_bond = Molecular_covalent_structure::SIMPLE_BOND;
      const typename Molecular_covalent_structure::Bond_type double_bond = Molecular_covalent_structure::DOUBLE_BOND;
      const bool proton_on_nd1_only = has_hd1 && !has_he2;
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, n_delta_1);
      S.add_bond(c_gamma, c_delta_2, double_bond);
      S.add_bond(n_delta_1, c_epsilon_1, proton_on_nd1_only ? single_bond : double_bond);
      S.add_bond(c_epsilon_1, n_epsilon_2, proton_on_nd1_only ? double_bond : single_bond);
      S.add_bond(c_delta_2, n_epsilon_2);
      
      if(this->m_coarse_level > 0)
        return;
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hb3 = this->make_atom(residue, S, "HB3", ter);
      Particle_rep hd2 = this->make_atom(residue, S, "HD2", ter);
      Particle_rep he1 = this->make_atom(residue, S, "HE1", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb2);
      S.add_bond(c_beta, hb3);
      S.add_bond(c_delta_2, hd2);
      S.add_bond(c_epsilon_1, he1);
      if(has_hd1) {
        Particle_rep hd1 = this->make_atom(residue, S, "HD1", ter);
        S.add_bond(n_delta_1, hd1);
      }
      if(has_he2) {
        Particle_rep he2 = this->make_atom(residue, S, "HE2", ter);
        S.add_bond(n_epsilon_2, he2);
      }

      return;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_lysine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      if(this->m_coarse_level == 3)
      {
        Particle_rep p1 = this->make_atom(residue, S, "C3-LYS-1");
        Particle_rep p2 = this->make_atom(residue, S, "Qd-LYS-2");
        S.add_bond(c_alpha, p1);
        S.add_bond(p1, p2);
        return;
      }
      
      Particle_rep c_beta = this->make_atom(residue, S, "CB", ter);
      Particle_rep c_gamma = this->make_atom(residue, S, "CG", ter);
      Particle_rep c_delta = this->make_atom(residue, S, "CD", ter);
      Particle_rep c_epsilon = this->make_atom(residue, S, "CE", ter);
      Particle_rep n_zeta = this->make_atom(residue, S, "NZ", ter);
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, c_delta);
      S.add_bond(c_delta, c_epsilon);
      S.add_bond(c_epsilon, n_zeta);
      
      if(this->m_coarse_level > 0)
        return;
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB3", ter);
      Particle_rep hg1 = this->make_atom(residue, S, "HG2", ter);
      Particle_rep hg2 = this->make_atom(residue, S, "HG3", ter);
      Particle_rep hd1 = this->make_atom(residue, S, "HD2", ter);
      Particle_rep hd2 = this->make_atom(residue, S, "HD3", ter);
      Particle_rep he1 = this->make_atom(residue, S, "HE2", ter);
      Particle_rep he2 = this->make_atom(residue, S, "HE3", ter);
      Particle_rep hz1 = this->make_atom(residue, S, "HZ1", ter);
      Particle_rep hz2 = this->make_atom(residue, S, "HZ2", ter);
      Particle_rep hz3 = this->make_atom(residue, S, "HZ3", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(c_gamma, hg1);
      S.add_bond(c_gamma, hg2);
      S.add_bond(c_delta, hd1);
      S.add_bond(c_delta, hd2);
      S.add_bond(c_epsilon, he1);
      S.add_bond(c_epsilon, he2);
      S.add_bond(n_zeta, hz1);
      S.add_bond(n_zeta, hz2);
      S.add_bond(n_zeta, hz3);

      return;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_arginine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      if(this->m_coarse_level == 3)
      {
        Particle_rep p1 = this->make_atom(residue, S, "P5-ARG-1");
        Particle_rep p2 = this->make_atom(residue, S, "N0-ARG-2");
        S.add_bond(c_alpha, p1);
        S.add_bond(p1, p2);
        return;
      }
      
      Particle_rep c_beta = this->make_atom(residue, S, "CB", ter);
      Particle_rep c_gamma = this->make_atom(residue, S, "CG", ter);
      Particle_rep c_delta = this->make_atom(residue, S, "CD", ter);
      Particle_rep n_epsilon = this->make_atom(residue, S, "NE", ter);
      Particle_rep c_zeta = this->make_atom(residue, S, "CZ", ter);
      Particle_rep n_heta_1 = this->make_atom(residue, S, "NH1", ter);
      Particle_rep n_heta_2 = this->make_atom(residue, S, "NH2", ter);

      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, c_delta);
      S.add_bond(c_delta, n_epsilon);
      S.add_bond(n_epsilon, c_zeta);
      S.add_bond(c_zeta, n_heta_1);
      S.add_bond(c_zeta, n_heta_2, Molecular_covalent_structure::DOUBLE_BOND);
      
      if(this->m_coarse_level > 0) { return; }

      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB3", ter);
      Particle_rep hg1 = this->make_atom(residue, S, "HG2", ter);
      Particle_rep hg2 = this->make_atom(residue, S, "HG3", ter);
      Particle_rep hd1 = this->make_atom(residue, S, "HD2", ter);
      Particle_rep hd2 = this->make_atom(residue, S, "HD3", ter);
      Particle_rep he = this->make_atom(residue, S, "HE", ter);
      Particle_rep hh11 = this->make_atom(residue, S, "HH11", ter);
      Particle_rep hh12 = this->make_atom(residue, S, "HH12", ter);
      Particle_rep hh21 = this->make_atom(residue, S, "HH21", ter);
      Particle_rep hh22 = this->make_atom(residue, S, "HH22", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(c_gamma, hg1);
      S.add_bond(c_gamma, hg2);
      S.add_bond(c_delta, hd1);
      S.add_bond(c_delta, hd2);
      S.add_bond(n_epsilon, he);
      S.add_bond(n_heta_1, hh11);
      S.add_bond(n_heta_1, hh12);
      S.add_bond(n_heta_2, hh21);
      S.add_bond(n_heta_2, hh22);

      return;
    }

    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_unknown(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter) const {
      if (this->m_coarse_level == 3) { return; }

      Particle_rep c_beta = this->make_atom(residue, S, "CB", ter);
      S.add_bond(c_alpha, c_beta);
     
      if(this->m_coarse_level > 0) { return; }

      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB1", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hb3 = this->make_atom(residue, S, "HB3", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(c_beta, hb3);

      return;
    }


    template <class Molecular_covalent_structure>
    template <class Residue_info>
    Residue_info
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    resolve_histidine(const Residue_info& residue_info) const {
      const std::string& name = residue_info.name;
      if (name != "HIS" && name != "HID" && name != "HIE" && name != "HIP" && name != "HSD" && name != "HSE" && name != "HSP")
        return residue_info;

      Residue_info resolved = residue_info;
      if (this->m_coarse_level > 0) {
        resolved.name = "HIS";
        return resolved;
      }
      if (name != "HIS")
        return resolved;

      // HIS: protons of the file
      bool has_hd1 = false, has_he2 = false;
      const char chain = residue_info.chain_name[0];
      const char inscode = residue_info.inscode == "" ? ' ' : residue_info.inscode[0];
      if (m_model && m_model->has_residue(chain, residue_info.seqnum, inscode)) {
        const auto& res = m_model->get_residue(chain, residue_info.seqnum, inscode);
        for (auto it = res.atoms_begin(); it != res.atoms_end(); ++it) {
          has_hd1 = has_hd1 || it->atom_name() == "HD1";
          has_he2 = has_he2 || it->atom_name() == "HE2";
        }
      }
      resolved.name = has_hd1 && has_he2 ? "HIP" : (has_hd1 ? "HID" : "HIE");
      return resolved;
    }

    template <class Molecular_covalent_structure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    convert_residue(Residue& residue) const {
      
      if (!m_model || !m_model->has_residue(residue.chain_name[0], residue.seqnum))
        return;

      std::string ms_res_name = m_model->get_residue(residue.chain_name[0], residue.seqnum).residue_name();
      // Using get_or_create to get non const objects
      // TODO Non const accessors should be added to molecular system
      auto& res = m_model->get_or_create_chain(residue.chain_name[0]).get_or_create_residue(ms_res_name, residue.seqnum, residue.inscode == "" ? ' ' : residue.inscode[0]);
      auto ait = res.atoms_begin(), aite = res.atoms_end();

      if (ms_res_name == "MSE")
      {
        for(; ait != aite; ait++) {
          if (ait->atom_name() == "SE"){
            ait->atom_name() = "SD";
            ait->element() = "S";
          }
        }
        res.residue_name() = "MET";
      }
      else if (ms_res_name == "SEC"){
        for(; ait != aite; ait++) {

          if (ait->atom_name() == "SE"){
            ait->atom_name() = "SG";
            ait->element() = "S";
          }
        }
        res.residue_name() = "SEC";
      }
      else{
        res.residue_name() = "UNK";
        res.empty_atoms();
      } 
    }




  }//end namespace CSB
}//end namespace SBL
