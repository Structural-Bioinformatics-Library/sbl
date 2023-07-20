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

#include <SBL/CSB/Molecular_covalent_structure.hpp>

namespace SBL {
  namespace CSB {

    //List of classes
    template <class CovalentStructure> class T_Molecular_covalent_structure_builder_for_proteins;

    /**
       \sbl_add_package_main_class{Molecular_covalent_structure, T_Molecular_covalent_structure_builder_for_proteins,
       Builds a covalent structure from a given model.,

       \details Builds a covalent structure from a given model. It
       can handle different level of coarse graining\, where vertices
       may represent any atom\, heavy atom or residues. The input is a
       map from chain identifiers to list of pairs (res_id\, res_name)
       representing the residues.

       \tparam CovalentStructure Representation of a covalent structure of a conformation.

       }
    */
    template <class Molecular_covalent_structure_>
    class T_Molecular_covalent_structure_builder_for_proteins
    {

    public:
      typedef Molecular_covalent_structure_ Molecular_covalent_structure;

    private:
      typedef T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure_> Self;

      typedef typename Molecular_covalent_structure::Particle_info Particle_info;
      
      typedef T_Particle_info_traits<Particle_info> Particle_info_traits;
      
      typedef typename Particle_info_traits::Aliases Particle_info_aliases;
      
      typedef typename Particle_info_traits::Builder Particle_info_builder;

      typedef typename Molecular_covalent_structure::Particle_rep Particle_rep;
      
    private:

      //Level of coarse graining the structure : 0 for none, 1 for
      //only heavy atoms, 2 for one vertex per residue, 3 martini coarse grain.
      unsigned m_coarse_level = 0;
      
      double m_squared_max_bond_distance = 9.;

      Particle_info_builder m_info_builder;
      
    public:
      
      inline T_Molecular_covalent_structure_builder_for_proteins(unsigned coarse_level = 0, double max_bond_distance = 3);

    private:
      template <class Residue>
      inline std::size_t make_glycine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0)const;
            
      template <class Residue>
      inline std::size_t make_alanine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline std::size_t make_serine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline std::size_t make_threonine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline std::size_t make_cysteine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline std::size_t make_valine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline std::size_t make_leucine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline std::size_t make_isoleucine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline std::size_t make_methionine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline std::size_t make_proline(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline std::size_t make_phenylalanine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline std::size_t make_tyrosine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline std::size_t make_tryptophan(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline std::size_t make_aspartic_acid(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline std::size_t make_glutamic_acid(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline std::size_t make_asparagine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline std::size_t make_glutamine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline std::size_t make_histidine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline std::size_t make_lysine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline std::size_t make_arginine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter = 0)const;

      //Check that a given atom is in the input residue
      template <class Residue>
      inline bool has_atom(Residue& residue, const std::string& atom_name)const;

      //Check that the C of a residue is enough close to the N of the next residue
      template <class Residue>
      inline bool check_residue_distance(Residue& r1, Residue& r2)const;

      template <class Residue>
      inline void check_embedded_particles(Residue& residue, std::size_t n, Molecular_covalent_structure& S)const;

      template <class Residue_info>
      inline std::size_t make_sidechain(const Residue_info& residue_info, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter, bool& b) const;

      template <class Residue_info>
      inline std::pair<std::size_t, std::pair<Particle_rep, Particle_rep> > make_backbone(const Residue_info& residue_info, Molecular_covalent_structure& S, Particle_rep& c_alpha, int ter = 0) const;

      template <class Residue_info>
      bool make_residues(const std::vector<Residue_info>& residue_infos, Molecular_covalent_structure& S) const;

      template <class Residue_info>
      Particle_rep make_first_residue(const Residue_info& residue, Molecular_covalent_structure& S, bool& b) const;

      template <class Residue_info>
      std::pair<Particle_rep, Particle_rep> make_residue(const Residue_info& residue_info, Molecular_covalent_structure& S, bool& b) const;

      template <class Residue_info>
      Particle_rep make_last_residue(const Residue_info& residue, Molecular_covalent_structure& S, bool& b) const;

      template <class Residue_info>
      std::pair<bool, Particle_rep> make_atom(const Residue_info& residue_info, Molecular_covalent_structure& S, const std::string& atom_name, int ter = 0) const;
      
    public:
      template <class Residue_info>
      void operator()(const std::map<std::string, std::vector<Residue_info>>& sys_res_ids, Molecular_covalent_structure& S) const;

      //! Adds a water molecule to the covalent structure and returns
      //! the oxygen / HOH particle.
      template <class Residue_info>
      inline Particle_rep add_water(const Residue_info& residue_info, Molecular_covalent_structure& S)const;

    };//end class T_Molecular_covalent_structure_builder_for_proteins
          
    template <class Molecular_covalent_structure>
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    T_Molecular_covalent_structure_builder_for_proteins(unsigned coarse_level, double max_bond_distance)
      : m_coarse_level(coarse_level),
        m_squared_max_bond_distance(max_bond_distance*max_bond_distance)
    {
    }

    // template <class Molecular_covalent_structure>
    // template <class Residue>
    // typename T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::Particle_rep
    // T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    // make_atom(Molecular_covalent_structure& S,const std::string& chain_id, const std::string& res_id, const std::string& res_name, const std::string& atom_name, int ter) const
    // {
    //   return S.add_particle(this->m_info_builder(S, chain_id, residue.residue_sequence_number(), residue.insertion_code(), res_name, atom_name, ter));
    // }
    
    template <class Molecular_covalent_structure>
    template <class Residue>
    std::size_t
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_glycine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      if(this->m_coarse_level > 0)
        return 0;

      std::size_t n = 0;
      std::pair<bool, Particle_rep> ha1 = this->make_atom(residue, S, "HA2", ter);
      n += ha1.first ? 1 : 0;
      std::pair<bool, Particle_rep> ha2 = this->make_atom(residue, S, "HA3", ter);
      n += ha2.first ? 1 : 0;
      S.add_bond(c_alpha, ha1.second);
      S.add_bond(c_alpha, ha2.second);
      return n;      
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>    
    std::size_t
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_alanine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter) const {
      if(this->m_coarse_level == 3) {
        return 0;
      }

      std::size_t n = 0;
      std::pair<bool, Particle_rep> c_beta = this->make_atom(residue, S, "CB", ter);
      n += c_beta.first ? 1 : 0;
      S.add_bond(c_alpha, c_beta.second);
      
      if(this->m_coarse_level > 0)
        return n;
      
      std::pair<bool, Particle_rep> ha = this->make_atom(residue, S, "HA", ter);
      n += ha.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb1 = this->make_atom(residue, S, "HB1", ter);
      n += hb1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb2 = this->make_atom(residue, S, "HB2", ter);
      n += hb2.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb3 = this->make_atom(residue, S, "HB3", ter);
      n += hb3.first ? 1 : 0;
      S.add_bond(c_alpha, ha.second);
      S.add_bond(c_beta.second, hb1.second);
      S.add_bond(c_beta.second, hb2.second);
      S.add_bond(c_beta.second, hb3.second);
      return n;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>    
    std::size_t
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_serine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      std::size_t n = 0;
      if(this->m_coarse_level == 3)
      {
        std::pair<bool, Particle_rep> p1 = this->make_atom(residue, S, "P1-SER-1");
        n += p1.first ? 1 : 0;
        S.add_bond(c_alpha, p1.second);
        return n;
      }
      
      std::pair<bool, Particle_rep> c_beta = this->make_atom(residue, S, "CB", ter);
      n += c_beta.first ? 1 : 0;
      std::pair<bool, Particle_rep> o_gamma = this->make_atom(residue, S, "OG", ter);
      n += o_gamma.first ? 1 : 0;
      S.add_bond(c_alpha, c_beta.second);
      S.add_bond(c_beta.second, o_gamma.second);
      
      if(this->m_coarse_level > 0)
        return n;
      std::pair<bool, Particle_rep> ha = this->make_atom(residue, S, "HA", ter);
      n += ha.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb1 = this->make_atom(residue, S, "HB2", ter);
      n += hb1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb2 = this->make_atom(residue, S, "HB3", ter);
      n += hb2.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg = this->make_atom(residue, S, "HG", ter);
      n += hg.first ? 1 : 0;
      S.add_bond(c_alpha, ha.second);
      S.add_bond(c_beta.second, hb1.second);
      S.add_bond(c_beta.second, hb2.second);
      S.add_bond(o_gamma.second, hg.second);
      return n;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>    
    std::size_t
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_threonine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      std::size_t n = 0;
      if(this->m_coarse_level == 3)
      {
        std::pair<bool, Particle_rep> p1 = this->make_atom(residue, S, "P1-THR-1");
        n += p1.first ? 1 : 0;
        S.add_bond(c_alpha, p1.second);
        return n;
      }

      std::pair<bool, Particle_rep> c_beta = this->make_atom(residue, S, "CB", ter);
      n += c_beta.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_gamma_2 = this->make_atom(residue, S, "CG2", ter);
      n += c_gamma_2.first ? 1 : 0;
      std::pair<bool, Particle_rep> o_gamma_1 = this->make_atom(residue, S, "OG1", ter);
      n += o_gamma_1.first ? 1 : 0;
      S.add_bond(c_alpha, c_beta.second);
      S.add_bond(c_beta.second, c_gamma_2.second);
      S.add_bond(c_beta.second, o_gamma_1.second);
      if(this->m_coarse_level > 0)
        return n;
      
      std::pair<bool, Particle_rep> ha = this->make_atom(residue, S, "HA", ter);
      n += ha.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb = this->make_atom(residue, S, "HB", ter);
      n += hb.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg21 = this->make_atom(residue, S, "HG21", ter);
      n += hg21.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg22 = this->make_atom(residue, S, "HG22", ter);
      n += hg22.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg23 = this->make_atom(residue, S, "HG23", ter);
      n += hg23.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg1 = this->make_atom(residue, S, "HG1", ter);
      n += hg1.first ? 1 : 0;
      S.add_bond(c_alpha, ha.second);
      S.add_bond(c_beta.second, hb.second);
      S.add_bond(c_gamma_2.second, hg21.second);
      S.add_bond(c_gamma_2.second, hg22.second);
      S.add_bond(c_gamma_2.second, hg23.second);
      S.add_bond(o_gamma_1.second, hg1.second);
      return n;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>        
    std::size_t
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_cysteine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      std::size_t n = 0;
      if(this->m_coarse_level == 3)
      {
        std::pair<bool, Particle_rep> p1 = this->make_atom(residue, S, "C5-CYS-1");
        n += p1.first ? 1 : 0;
        S.add_bond(c_alpha, p1.second);
        return n;
      }
      
      std::pair<bool, Particle_rep> c_beta = this->make_atom(residue, S, "CB", ter);
      n += c_beta.first ? 1 : 0;
      std::pair<bool, Particle_rep> s_gamma = this->make_atom(residue, S, "SG", ter);
      n += s_gamma.first ? 1 : 0;
      S.add_bond(c_alpha, c_beta.second);
      S.add_bond(c_beta.second, s_gamma.second);
      
      if(this->m_coarse_level > 0)
        return n;
      std::pair<bool, Particle_rep> ha = this->make_atom(residue, S, "HA", ter);
      n += ha.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb1 = this->make_atom(residue, S, "HB2", ter);
      n += hb1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb2 = this->make_atom(residue, S, "HB3", ter);
      n += hb2.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg = this->make_atom(residue, S, "HG", ter);
      n += hg.first ? 1 : 0;
      S.add_bond(c_alpha, ha.second);
      S.add_bond(c_beta.second, hb1.second);
      S.add_bond(c_beta.second, hb2.second);
      S.add_bond(s_gamma.second, hg.second);
      return n;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>        
    std::size_t
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_valine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      std::size_t n = 0;
      if(this->m_coarse_level == 3)
      {
        std::pair<bool, Particle_rep> p1 = this->make_atom(residue, S, "C2-VAL-1");
        n += p1.first ? 1 : 0;
        S.add_bond(c_alpha, p1.second);
        return n;
      }
      
      std::pair<bool, Particle_rep> c_beta = this->make_atom(residue, S, "CB", ter);
      n += c_beta.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_gamma_1 = this->make_atom(residue, S, "CG1", ter);
      n += c_gamma_1.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_gamma_2 = this->make_atom(residue, S, "CG2", ter);
      n += c_gamma_2.first ? 1 : 0;
      S.add_bond(c_alpha, c_beta.second);
      S.add_bond(c_beta.second, c_gamma_1.second);
      S.add_bond(c_beta.second, c_gamma_2.second);
      
      if(this->m_coarse_level > 0)
        return n;
      std::pair<bool, Particle_rep> ha = this->make_atom(residue, S, "HA", ter);
      n += ha.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb = this->make_atom(residue, S, "HB", ter);
      n += hb.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg11 = this->make_atom(residue, S, "HG11", ter);
      n += hg11.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg12 = this->make_atom(residue, S, "HG12", ter);
      n += hg12.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg13 = this->make_atom(residue, S, "HG13", ter);
      n += hg13.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg21 = this->make_atom(residue, S, "HG21", ter);
      n += hg21.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg22 = this->make_atom(residue, S, "HG22", ter);
      n += hg22.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg23 = this->make_atom(residue, S, "HG23", ter);
      n += hg23.first ? 1 : 0;
      S.add_bond(c_alpha, ha.second);
      S.add_bond(c_beta.second, hb.second);
      S.add_bond(c_gamma_1.second, hg11.second);
      S.add_bond(c_gamma_1.second, hg12.second);
      S.add_bond(c_gamma_1.second, hg13.second);
      S.add_bond(c_gamma_2.second, hg21.second);
      S.add_bond(c_gamma_2.second, hg22.second);
      S.add_bond(c_gamma_2.second, hg23.second);
      return n;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>    
    std::size_t
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_leucine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      std::size_t n = 0;
      if(this->m_coarse_level == 3)
      {
        std::pair<bool, Particle_rep> p1 = this->make_atom(residue, S, "C1-LEU-1");
        n += p1.first ? 1 : 0;
        S.add_bond(c_alpha, p1.second);
        return n;
      }
      
      std::pair<bool, Particle_rep> c_beta = this->make_atom(residue, S, "CB", ter);
      n += c_beta.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_gamma = this->make_atom(residue, S, "CG", ter);
      n += c_gamma.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_delta_1 = this->make_atom(residue, S, "CD1", ter);
      n += c_delta_1.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_delta_2 = this->make_atom(residue, S, "CD2", ter);
      n += c_delta_2.first ? 1 : 0;
      S.add_bond(c_alpha, c_beta.second);
      S.add_bond(c_beta.second, c_gamma.second);
      S.add_bond(c_gamma.second, c_delta_1.second);
      S.add_bond(c_gamma.second, c_delta_2.second);
      
      if(this->m_coarse_level > 0)
        return n;
      std::pair<bool, Particle_rep> ha = this->make_atom(residue, S, "HA", ter);
      n += ha.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb1 = this->make_atom(residue, S, "HB2", ter);
      n += hb1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb2 = this->make_atom(residue, S, "HB3", ter);
      n += hb2.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg = this->make_atom(residue, S, "HG", ter);
      n += hg.first ? 1 : 0;
      std::pair<bool, Particle_rep> hd11 = this->make_atom(residue, S, "HD11", ter);
      n += hd11.first ? 1 : 0;
      std::pair<bool, Particle_rep> hd12 = this->make_atom(residue, S, "HD12", ter);
      n += hd12.first ? 1 : 0;
      std::pair<bool, Particle_rep> hd13 = this->make_atom(residue, S, "HD13", ter);
      n += hd13.first ? 1 : 0;
      std::pair<bool, Particle_rep> hd21 = this->make_atom(residue, S, "HD21", ter);
      n += hd21.first ? 1 : 0;
      std::pair<bool, Particle_rep> hd22 = this->make_atom(residue, S, "HD22", ter);
      n += hd22.first ? 1 : 0;
      std::pair<bool, Particle_rep> hd23 = this->make_atom(residue, S, "HD23", ter);
      n += hd23.first ? 1 : 0;
      S.add_bond(c_alpha, ha.second);
      S.add_bond(c_beta.second, hb1.second);
      S.add_bond(c_beta.second, hb2.second);
      S.add_bond(c_gamma.second, hg.second);
      S.add_bond(c_delta_1.second, hd11.second);
      S.add_bond(c_delta_1.second, hd12.second);
      S.add_bond(c_delta_1.second, hd13.second);
      S.add_bond(c_delta_2.second, hd21.second);
      S.add_bond(c_delta_2.second, hd22.second);
      S.add_bond(c_delta_2.second, hd23.second);

      return n;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>        
    std::size_t
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_isoleucine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      std::size_t n = 0;
      if(this->m_coarse_level == 3)
      {
        std::pair<bool, Particle_rep> p1 = this->make_atom(residue, S, "C1-ISO-1");
        n += p1.first ? 1 : 0;
        S.add_bond(c_alpha, p1.second);
        return n;
      }
      
      std::pair<bool, Particle_rep> c_beta = this->make_atom(residue, S, "CB", ter);
      n += c_beta.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_gamma_2 = this->make_atom(residue, S, "CG2", ter);
      n += c_gamma_2.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_gamma_1 = this->make_atom(residue, S, "CG1", ter);
      n += c_gamma_1.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_delta = this->make_atom(residue, S, "CD1", ter);
      n += c_delta.first ? 1 : 0;
      S.add_bond(c_alpha, c_beta.second);
      S.add_bond(c_beta.second, c_gamma_1.second);
      S.add_bond(c_gamma_1.second, c_delta.second);
      S.add_bond(c_beta.second, c_gamma_2.second);
      
      if(this->m_coarse_level > 0)
        return n;
      std::pair<bool, Particle_rep> ha = this->make_atom(residue, S, "HA", ter);
      n += ha.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb = this->make_atom(residue, S, "HB", ter);
      n += hb.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg21 = this->make_atom(residue, S, "HG21", ter);
      n += hg21.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg22 = this->make_atom(residue, S, "HG22", ter);
      n += hg22.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg23 = this->make_atom(residue, S, "HG23", ter);
      n += hg23.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg11 = this->make_atom(residue, S, "HG12", ter);
      n += hg11.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg12 = this->make_atom(residue, S, "HG13", ter);
      n += hg12.first ? 1 : 0;
      std::pair<bool, Particle_rep> hd1 = this->make_atom(residue, S, "HD11", ter);
      n += hd1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hd2 = this->make_atom(residue, S, "HD12", ter);
      n += hd2.first ? 1 : 0;
      std::pair<bool, Particle_rep> hd3 = this->make_atom(residue, S, "HD13", ter);
      n += hd3.first ? 1 : 0;
      S.add_bond(c_alpha, ha.second);
      S.add_bond(c_beta.second, hb.second);
      S.add_bond(c_gamma_1.second, hg11.second);
      S.add_bond(c_gamma_1.second, hg12.second);
      S.add_bond(c_delta.second, hd1.second);
      S.add_bond(c_delta.second, hd2.second);
      S.add_bond(c_delta.second, hd3.second);
      S.add_bond(c_gamma_2.second, hg21.second);
      S.add_bond(c_gamma_2.second, hg22.second);
      S.add_bond(c_gamma_2.second, hg23.second);

      return n;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>        
    std::size_t
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_methionine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      std::size_t n = 0;
      if(this->m_coarse_level == 3)
      {
        std::pair<bool, Particle_rep> p1 = this->make_atom(residue, S, "C5-MET-1");
        n += p1.first ? 1 : 0;
        S.add_bond(c_alpha, p1.second);
        return n;
      }
      
      std::pair<bool, Particle_rep> c_beta = this->make_atom(residue, S, "CB", ter);
      n += c_beta.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_gamma = this->make_atom(residue, S, "CG", ter);
      n += c_gamma.first ? 1 : 0;
      std::pair<bool, Particle_rep> s_delta = this->make_atom(residue, S, "SD", ter);
      n += s_delta.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_epsilon = this->make_atom(residue, S, "CE", ter);
      n += c_epsilon.first ? 1 : 0;
      S.add_bond(c_alpha, c_beta.second);
      S.add_bond(c_beta.second, c_gamma.second);
      S.add_bond(c_gamma.second, s_delta.second);
      S.add_bond(s_delta.second, c_epsilon.second);
      
      if(this->m_coarse_level > 0)
        return n;
      std::pair<bool, Particle_rep> ha = this->make_atom(residue, S, "HA", ter);
      n += ha.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb1 = this->make_atom(residue, S, "HB2", ter);
      n += hb1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb2 = this->make_atom(residue, S, "HB3", ter);
      n += hb2.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg1 = this->make_atom(residue, S, "HG2", ter);
      n += hg1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg2 = this->make_atom(residue, S, "HG3", ter);
      n += hg2.first ? 1 : 0;
      std::pair<bool, Particle_rep> he1 = this->make_atom(residue, S, "HE1", ter);
      n += he1.first ? 1 : 0;
      std::pair<bool, Particle_rep> he2 = this->make_atom(residue, S, "HE2", ter);
      n += he2.first ? 1 : 0;
      std::pair<bool, Particle_rep> he3 = this->make_atom(residue, S, "HE3", ter);
      n += he3.first ? 1 : 0;
      S.add_bond(c_alpha, ha.second);
      S.add_bond(c_beta.second, hb1.second);
      S.add_bond(c_beta.second, hb2.second);
      S.add_bond(c_gamma.second, hg1.second);
      S.add_bond(c_gamma.second, hg2.second);
      S.add_bond(c_epsilon.second, he1.second);
      S.add_bond(c_epsilon.second, he2.second);
      S.add_bond(c_epsilon.second, he3.second);

      return n;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>        
    std::size_t
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_proline(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      std::size_t n = 0;
      if(this->m_coarse_level == 3)
      {
        std::pair<bool, Particle_rep> p1 = this->make_atom(residue, S, "C2-PRO-1");
        n += p1.first ? 1 : 0;
        S.add_bond(c_alpha, p1.second);
        return n;
      }
      
      std::pair<bool, Particle_rep> c_beta = this->make_atom(residue, S, "CB", ter);
      n += c_beta.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_gamma = this->make_atom(residue, S, "CG", ter);
      n += c_gamma.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_delta = this->make_atom(residue, S, "CD", ter);
      n += c_delta.first ? 1 : 0;
      S.add_bond(c_alpha, c_beta.second);
      S.add_bond(c_beta.second, c_gamma.second);
      S.add_bond(c_gamma.second, c_delta.second);
      
      if(this->m_coarse_level > 0)
        return n;
      std::pair<bool, Particle_rep> ha = this->make_atom(residue, S, "HA", ter);
      n += ha.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb2 = this->make_atom(residue, S, "HB2", ter);
      n += hb2.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb3 = this->make_atom(residue, S, "HB3", ter);
      n += hb3.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg1 = this->make_atom(residue, S, "HG2", ter);
      n += hg1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg2 = this->make_atom(residue, S, "HG3", ter);
      n += hg2.first ? 1 : 0;
      std::pair<bool, Particle_rep> hd1 = this->make_atom(residue, S, "HD2", ter);
      n += hd1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hd2 = this->make_atom(residue, S, "HD3", ter);
      n += hd2.first ? 1 : 0;
      S.add_bond(c_alpha, ha.second);
      S.add_bond(c_beta.second, hb2.second);
      S.add_bond(c_beta.second, hb3.second);
      S.add_bond(c_gamma.second, hg1.second);
      S.add_bond(c_gamma.second, hg2.second);
      S.add_bond(c_delta.second, hd1.second);
      S.add_bond(c_delta.second, hd2.second);

      return n;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>        
    std::size_t
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_phenylalanine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      std::size_t n = 0;
      if(this->m_coarse_level == 3)
      {
        std::pair<bool, Particle_rep> p1 = this->make_atom(residue, S, "SC4-PHE-1");
        n += p1.first ? 1 : 0;
        std::pair<bool, Particle_rep> p2 = this->make_atom(residue, S, "SC4-PHE-2");
        n += p2.first ? 1 : 0;
        std::pair<bool, Particle_rep> p3 = this->make_atom(residue, S, "SC4-PHE-3");
        n += p3.first ? 1 : 0;
        S.add_bond(c_alpha, p1.second);
        S.add_bond(p1.second, p2.second);
        S.add_bond(p1.second, p3.second);
        S.add_bond(p2.second, p3.second);
        return n;
      }
      
      std::pair<bool, Particle_rep> c_beta = this->make_atom(residue, S, "CB", ter);
      n += c_beta.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_gamma = this->make_atom(residue, S, "CG", ter);
      n += c_gamma.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_delta_1 = this->make_atom(residue, S, "CD1", ter);
      n += c_delta_1.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_delta_2 = this->make_atom(residue, S, "CD2", ter);
      n += c_delta_2.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_epsilon_1 = this->make_atom(residue, S, "CE1", ter);
      n += c_epsilon_1.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_epsilon_2 = this->make_atom(residue, S, "CE2", ter);
      n += c_epsilon_2.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_zeta = this->make_atom(residue, S, "CZ", ter);
      n += c_zeta.first ? 1 : 0;
      S.add_bond(c_alpha, c_beta.second);
      S.add_bond(c_beta.second, c_gamma.second);
      S.add_bond(c_gamma.second, c_delta_1.second, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c_gamma.second, c_delta_2.second);
      S.add_bond(c_delta_1.second, c_epsilon_1.second);
      S.add_bond(c_delta_2.second, c_epsilon_2.second, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c_epsilon_1.second, c_zeta.second, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c_epsilon_2.second, c_zeta.second);
      
      if(this->m_coarse_level > 0)
        return n;
      std::pair<bool, Particle_rep> ha = this->make_atom(residue, S, "HA", ter);
      n += ha.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb1 = this->make_atom(residue, S, "HB2", ter);
      n += hb1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb2 = this->make_atom(residue, S, "HB3", ter);
      n += hb2.first ? 1 : 0;
      std::pair<bool, Particle_rep> hd1 = this->make_atom(residue, S, "HD1", ter);
      n += hd1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hd2 = this->make_atom(residue, S, "HD2", ter);
      n += hd2.first ? 1 : 0;
      std::pair<bool, Particle_rep> he1 = this->make_atom(residue, S, "HE1", ter);
      n += he1.first ? 1 : 0;
      std::pair<bool, Particle_rep> he2 = this->make_atom(residue, S, "HE2", ter);
      n += he2.first ? 1 : 0;
      std::pair<bool, Particle_rep> hz = this->make_atom(residue, S, "HZ", ter);
      n += hz.first ? 1 : 0;
      S.add_bond(c_alpha, ha.second);
      S.add_bond(c_beta.second, hb1.second);
      S.add_bond(c_beta.second, hb2.second);
      S.add_bond(c_delta_1.second, hd1.second);
      S.add_bond(c_delta_2.second, hd2.second);
      S.add_bond(c_epsilon_1.second, he1.second);
      S.add_bond(c_epsilon_2.second, he2.second);
      S.add_bond(c_zeta.second, hz.second);

      return n;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>     
    std::size_t
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_tyrosine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      std::size_t n = 0;
      if(this->m_coarse_level == 3)
      {
        std::pair<bool, Particle_rep> p1 = this->make_atom(residue, S, "SC4-TYR-1");
        n += p1.first ? 1 : 0;
        std::pair<bool, Particle_rep> p2 = this->make_atom(residue, S, "SC4-TYR-2");
        n += p2.first ? 1 : 0;
        std::pair<bool, Particle_rep> p3 = this->make_atom(residue, S, "SP1-TYR-3");
        n += p3.first ? 1 : 0;
        S.add_bond(c_alpha, p1.second);
        S.add_bond(p1.second, p2.second);
        S.add_bond(p1.second, p3.second);
        S.add_bond(p2.second, p3.second);
        return n;
      }
      
      std::pair<bool, Particle_rep> c_beta = this->make_atom(residue, S, "CB", ter);
      n += c_beta.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_gamma = this->make_atom(residue, S, "CG", ter);
      n += c_gamma.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_delta_1 = this->make_atom(residue, S, "CD1", ter);
      n += c_delta_1.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_delta_2 = this->make_atom(residue, S, "CD2", ter);
      n += c_delta_2.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_epsilon_1 = this->make_atom(residue, S, "CE1", ter);
      n += c_epsilon_1.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_epsilon_2 = this->make_atom(residue, S, "CE2", ter);
      n += c_epsilon_2.first ? 1 : 0;
      std::pair<bool, Particle_rep> o_heta = this->make_atom(residue, S, "OH", ter);
      n += o_heta.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_zeta = this->make_atom(residue, S, "CZ", ter);
      n += c_zeta.first ? 1 : 0;
      S.add_bond(c_alpha, c_beta.second);
      S.add_bond(c_beta.second, c_gamma.second);
      S.add_bond(c_gamma.second, c_delta_1.second, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c_gamma.second, c_delta_2.second);
      S.add_bond(c_delta_1.second, c_epsilon_1.second);
      S.add_bond(c_delta_2.second, c_epsilon_2.second, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c_epsilon_1.second, c_zeta.second, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c_epsilon_2.second, c_zeta.second);
      S.add_bond(c_zeta.second, o_heta.second);
      
      if(this->m_coarse_level > 0)
        return n;
      std::pair<bool, Particle_rep> ha = this->make_atom(residue, S, "HA", ter);
      n += ha.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb1 = this->make_atom(residue, S, "HB2", ter);
      n += hb1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb2 = this->make_atom(residue, S, "HB3", ter);
      n += hb2.first ? 1 : 0;
      std::pair<bool, Particle_rep> hd1 = this->make_atom(residue, S, "HD1", ter);
      n += hd1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hd2 = this->make_atom(residue, S, "HD2", ter);
      n += hd2.first ? 1 : 0;
      std::pair<bool, Particle_rep> hh = this->make_atom(residue, S, "HH", ter);
      n += hh.first ? 1 : 0;
      std::pair<bool, Particle_rep> he1 = this->make_atom(residue, S, "HE1", ter);
      n += he1.first ? 1 : 0;
      std::pair<bool, Particle_rep> he2 = this->make_atom(residue, S, "HE2", ter);
      n += he2.first ? 1 : 0;
      std::pair<bool, Particle_rep> hz = this->make_atom(residue, S, "HZ", ter);
      n += hz.first ? 1 : 0;
      S.add_bond(c_alpha, ha.second);
      S.add_bond(c_beta.second, hb1.second);
      S.add_bond(c_beta.second, hb2.second);
      S.add_bond(c_delta_1.second, hd1.second);
      S.add_bond(c_delta_2.second, hd2.second);
      S.add_bond(c_epsilon_1.second, he1.second);
      S.add_bond(c_epsilon_2.second, he2.second);
      S.add_bond(o_heta.second, hh.second);
      S.add_bond(c_zeta.second, hz.second);
      return n;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>        
    std::size_t
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_tryptophan(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      std::size_t n = 0;
      if(this->m_coarse_level == 3)
      {
        std::pair<bool, Particle_rep> p1 = this->make_atom(residue, S, "SC4-TRP-1");
        n += p1.first ? 1 : 0;
        std::pair<bool, Particle_rep> p2 = this->make_atom(residue, S, "SP1-TRP-2");
        n += p2.first ? 1 : 0;
        std::pair<bool, Particle_rep> p3 = this->make_atom(residue, S, "SC4-TRP-3");
        n += p3.first ? 1 : 0;
        std::pair<bool, Particle_rep> p4 = this->make_atom(residue, S, "SC4-TRP-4");
        n += p4.first ? 1 : 0;
        S.add_bond(c_alpha, p1.second);
        S.add_bond(p1.second, p2.second);
        S.add_bond(p1.second, p3.second);
        S.add_bond(p2.second, p3.second);
        S.add_bond(p2.second, p4.second);
        S.add_bond(p3.second, p4.second);
        return n;
      }
      
      std::pair<bool, Particle_rep> c_beta = this->make_atom(residue, S, "CB", ter);
      n += c_beta.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_gamma = this->make_atom(residue, S, "CG", ter);
      n += c_gamma.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_delta_1 = this->make_atom(residue, S, "CD1", ter);
      n += c_delta_1.first ? 1 : 0;
      std::pair<bool, Particle_rep> n_epsilon_1 = this->make_atom(residue, S, "NE1", ter);
      n += n_epsilon_1.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_delta_2 = this->make_atom(residue, S, "CD2", ter);
      n += c_delta_2.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_epsilon_2 = this->make_atom(residue, S, "CE2", ter);
      n += c_epsilon_2.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_epsilon_3 = this->make_atom(residue, S, "CE3", ter);
      n += c_epsilon_3.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_zeta_2 = this->make_atom(residue, S, "CZ2", ter);
      n += c_zeta_2.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_zeta_3 = this->make_atom(residue, S, "CZ3", ter);
      n += c_zeta_3.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_heta_2 = this->make_atom(residue, S, "CH2", ter);
      n += c_heta_2.first ? 1 : 0;
      S.add_bond(c_alpha, c_beta.second);
      S.add_bond(c_beta.second, c_gamma.second);
      S.add_bond(c_gamma.second, c_delta_1.second, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c_gamma.second, c_delta_2.second);
      S.add_bond(c_delta_1.second, n_epsilon_1.second);
      S.add_bond(c_delta_2.second, c_epsilon_2.second);
      S.add_bond(c_delta_2.second, c_epsilon_3.second, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c_epsilon_3.second, c_zeta_3.second, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c_epsilon_2.second, c_zeta_2.second);
      S.add_bond(c_zeta_2.second, c_heta_2.second);
      S.add_bond(c_zeta_3.second, c_heta_2.second, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(n_epsilon_1.second, c_epsilon_2.second);
      
      if(this->m_coarse_level > 0)
        return n;
      std::pair<bool, Particle_rep> ha = this->make_atom(residue, S, "HA", ter);
      n += ha.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb2 = this->make_atom(residue, S, "HB2", ter);
      n += hb2.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb3 = this->make_atom(residue, S, "HB3", ter);
      n += hb3.first ? 1 : 0;
      std::pair<bool, Particle_rep> hd1 = this->make_atom(residue, S, "HD1", ter);
      n += hd1.first ? 1 : 0;
      std::pair<bool, Particle_rep> he1 = this->make_atom(residue, S, "HE1", ter); 
      n += he1.first ? 1 : 0;
      std::pair<bool, Particle_rep> he3 = this->make_atom(residue, S, "HE3", ter);    
      n += he3.first ? 1 : 0;
      std::pair<bool, Particle_rep> hz2 = this->make_atom(residue, S, "HZ2", ter);  
      n += hz2.first ? 1 : 0;
      std::pair<bool, Particle_rep> hz3 = this->make_atom(residue, S, "HZ3", ter);
      n += hz3.first ? 1 : 0;
      std::pair<bool, Particle_rep> hh2 = this->make_atom(residue, S, "HH2", ter);
      n += hh2.first ? 1 : 0;
      S.add_bond(c_alpha, ha.second);
      S.add_bond(c_beta.second, hb2.second);
      S.add_bond(c_beta.second, hb3.second);
      S.add_bond(c_delta_1.second, hd1.second);
      S.add_bond(n_epsilon_1.second, he1.second);
      S.add_bond(c_epsilon_3.second, he3.second);
      S.add_bond(c_zeta_2.second, hz2.second);
      S.add_bond(c_zeta_3.second, hz3.second);
      S.add_bond(c_heta_2.second, hh2.second);

      return n;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>        
    std::size_t
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_aspartic_acid(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      std::size_t n = 0;
      if(this->m_coarse_level == 3)
      {
        std::pair<bool, Particle_rep> p1 = this->make_atom(residue, S, "Qa-ASP-1");
        n += p1.first ? 1 : 0;
        S.add_bond(c_alpha, p1.second);
        return n;
      }
      
      std::pair<bool, Particle_rep> c_beta = this->make_atom(residue, S, "CB", ter);
      n += c_beta.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_gamma = this->make_atom(residue, S, "CG", ter);
      n += c_gamma.first ? 1 : 0;
      std::pair<bool, Particle_rep> o_delta_1 = this->make_atom(residue, S, "OD1", ter);
      n += o_delta_1.first ? 1 : 0;
      std::pair<bool, Particle_rep> o_delta_2 = this->make_atom(residue, S, "OD2", ter);
      n += o_delta_2.first ? 1 : 0;
      S.add_bond(c_alpha, c_beta.second);
      S.add_bond(c_beta.second, c_gamma.second);
      S.add_bond(c_gamma.second, o_delta_1.second, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c_gamma.second, o_delta_2.second);
      
      if(this->m_coarse_level > 0)
        return n;
      std::pair<bool, Particle_rep> ha = this->make_atom(residue, S, "HA", ter);
      n += ha.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb1 = this->make_atom(residue, S, "HB2", ter);
      n += hb1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb2 = this->make_atom(residue, S, "HB3", ter);
      n += hb2.first ? 1 : 0;
      std::pair<bool, Particle_rep> hd2 = this->make_atom(residue, S, "HD2", ter);
      n += hd2.first ? 1 : 0;
      S.add_bond(c_alpha, ha.second);
      S.add_bond(c_beta.second, hb1.second);
      S.add_bond(c_beta.second, hb2.second);
      S.add_bond(o_delta_2.second, hd2.second);

      return n;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>        
    std::size_t
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_glutamic_acid(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      std::size_t n = 0;
      if(this->m_coarse_level == 3)
      {
        std::pair<bool, Particle_rep> p1 = this->make_atom(residue, S, "Qa-GLU-1");
        n += p1.first ? 1 : 0;
        S.add_bond(c_alpha, p1.second);
        return n;
      }
      
      std::pair<bool, Particle_rep> c_beta = this->make_atom(residue, S, "CB", ter);
      n += c_beta.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_gamma = this->make_atom(residue, S, "CG", ter);
      n += c_gamma.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_delta = this->make_atom(residue, S, "CD", ter);
      n += c_delta.first ? 1 : 0;
      std::pair<bool, Particle_rep> o_epsilon_1 = this->make_atom(residue, S, "OE1", ter);
      n += o_epsilon_1.first ? 1 : 0;
      std::pair<bool, Particle_rep> o_epsilon_2 = this->make_atom(residue, S, "OE2", ter);
      n += o_epsilon_2.first ? 1 : 0;
      S.add_bond(c_alpha, c_beta.second);
      S.add_bond(c_beta.second, c_gamma.second);
      S.add_bond(c_gamma.second, c_delta.second);
      S.add_bond(c_delta.second, o_epsilon_1.second, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c_delta.second, o_epsilon_2.second);
      
      if(this->m_coarse_level > 0)
        return n;
      std::pair<bool, Particle_rep> ha = this->make_atom(residue, S, "HA", ter);
      n += ha.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb1 = this->make_atom(residue, S, "HB2", ter);
      n += hb1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb2 = this->make_atom(residue, S, "HB3", ter);
      n += hb2.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg1 = this->make_atom(residue, S, "HG2", ter);
      n += hg1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg2 = this->make_atom(residue, S, "HG3", ter);
      n += hg2.first ? 1 : 0;
      std::pair<bool, Particle_rep> he2 = this->make_atom(residue, S, "HE2", ter);
      n += he2.first ? 1 : 0;
      S.add_bond(c_alpha, ha.second);
      S.add_bond(c_beta.second, hb1.second);
      S.add_bond(c_beta.second, hb2.second);
      S.add_bond(c_gamma.second, hg1.second);
      S.add_bond(c_gamma.second, hg2.second);
      S.add_bond(o_epsilon_2.second, he2.second);

      return n;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>        
    std::size_t
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_asparagine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      std::size_t n = 0;
      if(this->m_coarse_level == 3)
      {
        std::pair<bool, Particle_rep> p1 = this->make_atom(residue, S, "P5-ASP-1");
        n += p1.first ? 1 : 0;
        S.add_bond(c_alpha, p1.second);
        return n;
      }
      
      std::pair<bool, Particle_rep> c_beta = this->make_atom(residue, S, "CB", ter);
      n += c_beta.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_gamma = this->make_atom(residue, S, "CG", ter);
      n += c_gamma.first ? 1 : 0;
      std::pair<bool, Particle_rep> o_delta_1 = this->make_atom(residue, S, "OD1", ter);
      n += o_delta_1.first ? 1 : 0;
      std::pair<bool, Particle_rep> n_delta_2 = this->make_atom(residue, S, "ND2", ter);
      n += n_delta_2.first ? 1 : 0;
      S.add_bond(c_alpha, c_beta.second);
      S.add_bond(c_beta.second, c_gamma.second);
      S.add_bond(c_gamma.second, o_delta_1.second, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c_gamma.second, n_delta_2.second);
      
      if(this->m_coarse_level > 0)
        return n;
      std::pair<bool, Particle_rep> ha = this->make_atom(residue, S, "HA", ter);
      n += ha.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb1 = this->make_atom(residue, S, "HB2", ter);
      n += hb1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb2 = this->make_atom(residue, S, "HB3", ter);
      n += hb2.first ? 1 : 0;
      std::pair<bool, Particle_rep> hd21 = this->make_atom(residue, S, "HD21", ter);
      n += hd21.first ? 1 : 0;
      std::pair<bool, Particle_rep> hd22 = this->make_atom(residue, S, "HD22", ter);
      n += hd22.first ? 1 : 0;
      S.add_bond(c_alpha, ha.second);
      S.add_bond(c_beta.second, hb1.second);
      S.add_bond(c_beta.second, hb2.second);
      S.add_bond(n_delta_2.second, hd21.second);
      S.add_bond(n_delta_2.second, hd22.second);

      return n;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>      
    std::size_t
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_glutamine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      std::size_t n = 0;
      if(this->m_coarse_level == 3)
      {
        std::pair<bool, Particle_rep> p1 = this->make_atom(residue, S, "P4-GLN-1");
        n += p1.first ? 1 : 0;
        S.add_bond(c_alpha, p1.second);
        return n;
      }
      
      std::pair<bool, Particle_rep> c_beta = this->make_atom(residue, S, "CB", ter);
      n += c_beta.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_gamma = this->make_atom(residue, S, "CG", ter);
      n += c_gamma.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_delta = this->make_atom(residue, S, "CD", ter);
      n += c_delta.first ? 1 : 0;
      std::pair<bool, Particle_rep> o_epsilon_1 = this->make_atom(residue, S, "OE1", ter);
      n += o_epsilon_1.first ? 1 : 0;
      std::pair<bool, Particle_rep> n_epsilon_2 = this->make_atom(residue, S, "NE2", ter);
      n += n_epsilon_2.first ? 1 : 0;
      S.add_bond(c_alpha, c_beta.second);
      S.add_bond(c_beta.second, c_gamma.second);
      S.add_bond(c_gamma.second, c_delta.second);
      S.add_bond(c_delta.second, o_epsilon_1.second, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(c_delta.second, n_epsilon_2.second);
      
      if(this->m_coarse_level > 0)
        return n;
      std::pair<bool, Particle_rep> ha = this->make_atom(residue, S, "HA", ter);
      n += ha.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb1 = this->make_atom(residue, S, "HB2", ter);
      n += hb1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb2 = this->make_atom(residue, S, "HB3", ter);
      n += hb2.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg1 = this->make_atom(residue, S, "HG2", ter);
      n += hg1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg2 = this->make_atom(residue, S, "HG3", ter);
      n += hg2.first ? 1 : 0;
      std::pair<bool, Particle_rep> he21 = this->make_atom(residue, S, "HE21", ter);
      n += he21.first ? 1 : 0;
      std::pair<bool, Particle_rep> he22 = this->make_atom(residue, S, "HE22", ter);
      n += he22.first ? 1 : 0;
      S.add_bond(c_alpha, ha.second);
      S.add_bond(c_beta.second, hb1.second);
      S.add_bond(c_beta.second, hb2.second);
      S.add_bond(c_gamma.second, hg1.second);
      S.add_bond(c_gamma.second, hg2.second);
      S.add_bond(n_epsilon_2.second, he21.second);
      S.add_bond(n_epsilon_2.second, he22.second);

      return n;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>      
    std::size_t
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_histidine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      std::size_t n = 0;
      if(this->m_coarse_level == 3)
      {
        std::pair<bool, Particle_rep> p1 = this->make_atom(residue, S, "SC4-HIS-1");
        n += p1.first ? 1 : 0;
        std::pair<bool, Particle_rep> p2 = this->make_atom(residue, S, "SP1-HIS-2");
        n += p2.first ? 1 : 0;
        std::pair<bool, Particle_rep> p3 = this->make_atom(residue, S, "SP1-HIS-3");
        n += p3.first ? 1 : 0;
        S.add_bond(c_alpha, p1.second);
        S.add_bond(p1.second, p2.second);
        S.add_bond(p1.second, p3.second);
        S.add_bond(p2.second, p3.second);
        return n;
      }
      
      std::pair<bool, Particle_rep> c_beta = this->make_atom(residue, S, "CB", ter);
      n += c_beta.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_gamma = this->make_atom(residue, S, "CG", ter);
      n += c_gamma.first ? 1 : 0;
      std::pair<bool, Particle_rep> n_delta_1 = this->make_atom(residue, S, "ND1", ter);
      n += n_delta_1.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_delta_2 = this->make_atom(residue, S, "CD2", ter);
      n += c_delta_2.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_epsilon_1 = this->make_atom(residue, S, "CE1", ter);
      n += c_epsilon_1.first ? 1 : 0;
      std::pair<bool, Particle_rep> n_epsilon_2 = this->make_atom(residue, S, "NE2", ter);
      n += n_epsilon_2.first ? 1 : 0;
      S.add_bond(c_alpha, c_beta.second);
      S.add_bond(c_beta.second, c_gamma.second);
      S.add_bond(c_gamma.second, n_delta_1.second);
      S.add_bond(c_gamma.second, c_delta_2.second, Molecular_covalent_structure::DOUBLE_BOND);
      S.add_bond(n_delta_1.second, c_epsilon_1.second);
      S.add_bond(c_delta_2.second, n_epsilon_2.second, Molecular_covalent_structure::DOUBLE_BOND);
      
      if(this->m_coarse_level > 0)
        return n;
      std::pair<bool, Particle_rep> ha = this->make_atom(residue, S, "HA", ter);
      n += ha.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb1 = this->make_atom(residue, S, "HB1", ter);
      n += hb1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb2 = this->make_atom(residue, S, "HB2", ter);
      n += hb2.first ? 1 : 0;
      std::pair<bool, Particle_rep> hd1 = this->make_atom(residue, S, "HD1", ter);
      n += hd1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hd2 = this->make_atom(residue, S, "HD2", ter);
      n += hd2.first ? 1 : 0;
      std::pair<bool, Particle_rep> he1 = this->make_atom(residue, S, "HE1", ter);
      n += he1.first ? 1 : 0;
      std::pair<bool, Particle_rep> he2 = this->make_atom(residue, S, "HE2", ter);
      n += he2.first ? 1 : 0;
      S.add_bond(c_alpha, ha.second);
      S.add_bond(c_beta.second, hb1.second);
      S.add_bond(c_beta.second, hb2.second);
      S.add_bond(n_delta_1.second, hd1.second);
      S.add_bond(c_delta_2.second, hd2.second);
      S.add_bond(c_epsilon_1.second, he1.second);
      S.add_bond(n_epsilon_2.second, he2.second);

      return n;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>        
    std::size_t
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_lysine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      std::size_t n = 0;
      if(this->m_coarse_level == 3)
      {
        std::pair<bool, Particle_rep> p1 = this->make_atom(residue, S, "C3-LYS-1");
        n += p1.first ? 1 : 0;
        std::pair<bool, Particle_rep> p2 = this->make_atom(residue, S, "Qd-LYS-2");
        n += p2.first ? 1 : 0;
        S.add_bond(c_alpha, p1.second);
        S.add_bond(p1.second, p2.second);
        return n;
      }
      
      std::pair<bool, Particle_rep> c_beta = this->make_atom(residue, S, "CB", ter);
      n += c_beta.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_gamma = this->make_atom(residue, S, "CG", ter);
      n += c_gamma.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_delta = this->make_atom(residue, S, "CD", ter);
      n += c_delta.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_epsilon = this->make_atom(residue, S, "CE", ter);
      n += c_epsilon.first ? 1 : 0;
      std::pair<bool, Particle_rep> n_zeta = this->make_atom(residue, S, "NZ", ter);
      n += n_zeta.first ? 1 : 0;
      S.add_bond(c_alpha, c_beta.second);
      S.add_bond(c_beta.second, c_gamma.second);
      S.add_bond(c_gamma.second, c_delta.second);
      S.add_bond(c_delta.second, c_epsilon.second);
      S.add_bond(c_epsilon.second, n_zeta.second);
      
      if(this->m_coarse_level > 0)
        return n;
      std::pair<bool, Particle_rep> ha = this->make_atom(residue, S, "HA", ter);
      n += ha.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb1 = this->make_atom(residue, S, "HB2", ter);
      n += hb1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb2 = this->make_atom(residue, S, "HB3", ter);
      n += hb2.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg1 = this->make_atom(residue, S, "HG2", ter);
      n += hg1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg2 = this->make_atom(residue, S, "HG3", ter);
      n += hg2.first ? 1 : 0;
      std::pair<bool, Particle_rep> hd1 = this->make_atom(residue, S, "HD2", ter);
      n += hd1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hd2 = this->make_atom(residue, S, "HD3", ter);
      n += hd2.first ? 1 : 0;
      std::pair<bool, Particle_rep> he1 = this->make_atom(residue, S, "HE2", ter);
      n += he1.first ? 1 : 0;
      std::pair<bool, Particle_rep> he2 = this->make_atom(residue, S, "HE3", ter);
      n += he2.first ? 1 : 0;
      std::pair<bool, Particle_rep> hz1 = this->make_atom(residue, S, "HZ1", ter);
      n += hz1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hz2 = this->make_atom(residue, S, "HZ2", ter);
      n += hz2.first ? 1 : 0;
      std::pair<bool, Particle_rep> hz3 = this->make_atom(residue, S, "HZ3", ter);
      n += hz3.first ? 1 : 0;
      S.add_bond(c_alpha, ha.second);
      S.add_bond(c_beta.second, hb1.second);
      S.add_bond(c_beta.second, hb2.second);
      S.add_bond(c_gamma.second, hg1.second);
      S.add_bond(c_gamma.second, hg2.second);
      S.add_bond(c_delta.second, hd1.second);
      S.add_bond(c_delta.second, hd2.second);
      S.add_bond(c_epsilon.second, he1.second);
      S.add_bond(c_epsilon.second, he2.second);
      S.add_bond(n_zeta.second, hz1.second);
      S.add_bond(n_zeta.second, hz2.second);
      S.add_bond(n_zeta.second, hz3.second);

      return n;
    }
      
    template <class Molecular_covalent_structure>
    template <class Residue>        
    std::size_t
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_arginine(Residue& residue, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter)const
    {
      std::size_t n = 0;
      if(this->m_coarse_level == 3)
      {
        std::pair<bool, Particle_rep> p1 = this->make_atom(residue, S, "P5-ARG-1");
        n += p1.first ? 1 : 0;
        std::pair<bool, Particle_rep> p2 = this->make_atom(residue, S, "N0-ARG-2");
        n += p2.first ? 1 : 0;
        S.add_bond(c_alpha, p1.second);
        S.add_bond(p1.second, p2.second);
        return n;
      }
      
      std::pair<bool, Particle_rep> c_beta = this->make_atom(residue, S, "CB", ter);
      n += c_beta.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_gamma = this->make_atom(residue, S, "CG", ter);
      n += c_gamma.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_delta = this->make_atom(residue, S, "CD", ter);
      n += c_delta.first ? 1 : 0;
      std::pair<bool, Particle_rep> n_epsilon = this->make_atom(residue, S, "NE", ter);
      n += n_epsilon.first ? 1 : 0;
      std::pair<bool, Particle_rep> c_zeta = this->make_atom(residue, S, "CZ", ter);
      n += c_zeta.first ? 1 : 0;
      std::pair<bool, Particle_rep> n_heta_1 = this->make_atom(residue, S, "NH1", ter);
      n += n_heta_1.first ? 1 : 0;
      std::pair<bool, Particle_rep> n_heta_2 = this->make_atom(residue, S, "NH2", ter);
      n += n_heta_2.first ? 1 : 0;
      S.add_bond(c_alpha, c_beta.second);
      S.add_bond(c_beta.second, c_gamma.second);
      S.add_bond(c_gamma.second, c_delta.second);
      S.add_bond(c_delta.second, n_epsilon.second);
      S.add_bond(n_epsilon.second, c_zeta.second);
      S.add_bond(c_zeta.second, n_heta_1.second);
      S.add_bond(c_zeta.second, n_heta_2.second, Molecular_covalent_structure::DOUBLE_BOND);
      
      if(this->m_coarse_level > 0)
        return n;
      std::pair<bool, Particle_rep> ha = this->make_atom(residue, S, "HA", ter);
      n += ha.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb1 = this->make_atom(residue, S, "HB2", ter);
      n += hb1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hb2 = this->make_atom(residue, S, "HB3", ter);
      n += hb2.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg1 = this->make_atom(residue, S, "HG2", ter);
      n += hg1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hg2 = this->make_atom(residue, S, "HG3", ter);
      n += hg2.first ? 1 : 0;
      std::pair<bool, Particle_rep> hd1 = this->make_atom(residue, S, "HD2", ter);
      n += hd1.first ? 1 : 0;
      std::pair<bool, Particle_rep> hd2 = this->make_atom(residue, S, "HD3", ter);
      n += hd2.first ? 1 : 0;
      std::pair<bool, Particle_rep> he = this->make_atom(residue, S, "HE", ter);
      n += he.first ? 1 : 0;
      std::pair<bool, Particle_rep> hh11 = this->make_atom(residue, S, "HH11", ter);
      n += hh11.first ? 1 : 0;
      std::pair<bool, Particle_rep> hh12 = this->make_atom(residue, S, "HH12", ter);
      n += hh12.first ? 1 : 0;
      std::pair<bool, Particle_rep> hh21 = this->make_atom(residue, S, "HH21", ter);
      n += hh21.first ? 1 : 0;
      std::pair<bool, Particle_rep> hh22 = this->make_atom(residue, S, "HH22", ter);
      n += hh22.first ? 1 : 0;
      S.add_bond(c_alpha, ha.second);
      S.add_bond(c_beta.second, hb1.second);
      S.add_bond(c_beta.second, hb2.second);
      S.add_bond(c_gamma.second, hg1.second);
      S.add_bond(c_gamma.second, hg2.second);
      S.add_bond(c_delta.second, hd1.second);
      S.add_bond(c_delta.second, hd2.second);
      S.add_bond(n_epsilon.second, he.second);
      S.add_bond(n_heta_1.second, hh11.second);
      S.add_bond(n_heta_1.second, hh12.second);
      S.add_bond(n_heta_2.second, hh21.second);
      S.add_bond(n_heta_2.second, hh22.second);

      return n;
    }

    template <class Molecular_covalent_structure>
    template <class Residue_info>
    std::pair<bool, typename T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::Particle_rep>
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_atom(const Residue_info& residue_info, Molecular_covalent_structure& S, const std::string& atom_name, int ter) const {
      std::string residue_name = std::get<1>(residue_info);
      int res_id = std::get<0>(residue_info);
      std::string chain_name = std::get<2>(residue_info);
      return std::make_pair(false, S.add_particle(this->m_info_builder(S, chain_name[0], res_id, residue_name, atom_name, ter)));
    }

    template <class Molecular_covalent_structure>
    template <class Residue_info>
    std::size_t
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_sidechain(const Residue_info& residue_info, Molecular_covalent_structure& S, Particle_rep c_alpha, int ter, bool& b)const
    {
      std::string residue_name = std::get<1>(residue_info);

      if(residue_name == "GLY" || residue_name == "G")
        return this->make_glycine(residue_info, S, c_alpha, ter);
      else if(residue_name == "ALA" || residue_name == "A")
        return this->make_alanine(residue_info, S, c_alpha, ter);
      else if(residue_name == "SER" || residue_name == "S")
        return this->make_serine(residue_info, S, c_alpha, ter);
      else if(residue_name == "THR" || residue_name == "T")
        return this->make_threonine(residue_info, S, c_alpha, ter);
      else if(residue_name == "CYS" || residue_name == "C")
        return this->make_cysteine(residue_info, S, c_alpha, ter);
      else if(residue_name == "VAL" || residue_name == "V")
        return this->make_valine(residue_info, S, c_alpha, ter);
      else if(residue_name == "LEU" || residue_name == "L")
        return this->make_leucine(residue_info, S, c_alpha, ter);
      else if(residue_name == "ILE" || residue_name == "I")
        return this->make_isoleucine(residue_info, S, c_alpha, ter);
      else if(residue_name == "MET" || residue_name == "M")
        return this->make_methionine(residue_info, S, c_alpha, ter);
      else if(residue_name == "PRO" || residue_name == "P")
        return this->make_proline(residue_info, S, c_alpha, ter);
      else if(residue_name == "PHE" || residue_name == "F")
        return this->make_phenylalanine(residue_info, S, c_alpha, ter);
      else if(residue_name == "TYR" || residue_name == "Y")
        return this->make_tyrosine(residue_info, S, c_alpha, ter);
      else if(residue_name == "TRP" || residue_name == "W")
        return this->make_tryptophan(residue_info, S, c_alpha, ter);
      else if(residue_name == "ASP" || residue_name == "D")
        return this->make_aspartic_acid(residue_info, S, c_alpha, ter);
      else if(residue_name == "GLU" || residue_name == "E")
        return this->make_glutamic_acid(residue_info, S, c_alpha, ter);
      else if(residue_name == "ASN" || residue_name == "N")
        return this->make_asparagine(residue_info, S, c_alpha, ter);
      else if(residue_name == "GLN" || residue_name == "Q")
        return this->make_glutamine(residue_info, S, c_alpha, ter);
      else if(residue_name == "HIS" || residue_name == "H")
        return this->make_histidine(residue_info, S, c_alpha, ter);
      else if(residue_name == "LYS" || residue_name == "K")
        return this->make_lysine(residue_info, S, c_alpha, ter);
      else if(residue_name == "ARG" || residue_name == "R")
        return this->make_arginine(residue_info, S, c_alpha, ter);
      else {
        std::cerr << "Error : residue " << residue_name << " number " << std::get<0>(residue_info) << " in chain " << std::get<2>(residue_info) << " is not a conventional residue. Aborting the current covalent structure building." << std::endl;
        b = false;
      }
      // //Case of coarse graining level 2 only
      // else if(residue_name == "ASX" || residue_name == "B")
      // 	return this->make_asx(residue_info, S, c_alpha, ter);
      // else if(residue_name == "GLX" || residue_name == "Z")
      // 	return this->make_glx(residue_info, S, c_alpha, ter);
      return 0;
    }

    template <class Molecular_covalent_structure>
    template <class Residue_info>
    std::pair<std::size_t,
	      std::pair<typename T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::Particle_rep,
            typename T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::Particle_rep> >
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_backbone(const Residue_info& residue_info, Molecular_covalent_structure& S, Particle_rep& c_alpha, int ter) const {
      std::size_t n = 0;
      if(this->m_coarse_level > 1) {
        std::pair<bool, Particle_rep> p = this->make_atom(residue_info, S, "CA");
        n += p.first ? 1 : 0;
        c_alpha = p.second;
        return std::make_pair(n, std::make_pair(c_alpha, c_alpha));
      }

      std::string resname = std::get<1>(residue_info);
      std::pair<bool, Particle_rep> nitrogen = this->make_atom(residue_info, S, "N", ter);
      n += nitrogen.first ? 1 : 0;
      std::pair<bool, Particle_rep> p = this->make_atom(residue_info, S, "CA", ter);
      n += p.first ? 1 : 0;
      c_alpha = p.second;
      std::pair<bool, Particle_rep> carbon = this->make_atom(residue_info, S, "C", ter);
      n += carbon.first ? 1 : 0;

      S.add_bond(nitrogen.second, c_alpha);
      S.add_bond(c_alpha, carbon.second);

      return std::make_pair(n, std::make_pair(nitrogen.second, carbon.second));
    }

    template <class Molecular_covalent_structure>
    template <class Residue_info>
    typename T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::Particle_rep
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_first_residue(const Residue_info& residue_info, Molecular_covalent_structure& S, bool& b) const {
      std::size_t n = 0;

      //Special case when the first residue is ACE in atomic representation (with or without hydrogens)
      if(this->m_coarse_level < 2 && std::get<1>(residue_info) == "ACE") {
        std::pair<bool, Particle_rep> ch3 = this->make_atom(residue_info, S, "CH3");
        n += ch3.first ? 1 : 0;
        std::pair<bool, Particle_rep> c = this->make_atom(residue_info, S, "C");
        n += c.first ? 1 : 0;
        std::pair<bool, Particle_rep> o = this->make_atom(residue_info, S, "O");
        n += o.first ? 1 : 0;
        S.add_bond(ch3.second, c.second);
        S.add_bond(c.second, o.second, Molecular_covalent_structure::DOUBLE_BOND);

        if(this->m_coarse_level == 0) {
          std::pair<bool, Particle_rep> hh1 = this->make_atom(residue_info, S, "HH31");
          n += hh1.first ? 1 : 0;
          std::pair<bool, Particle_rep> hh2 = this->make_atom(residue_info, S, "HH32");
          n += hh2.first ? 1 : 0;
          std::pair<bool, Particle_rep> hh3 = this->make_atom(residue_info, S, "HH33");
          n += hh3.first ? 1 : 0;
          S.add_bond(ch3.second, hh1.second);
          S.add_bond(ch3.second, hh2.second);
          S.add_bond(ch3.second, hh3.second);
        }

        return c.second;
      }

      Particle_rep c_alpha;
      // TODO:  backbone starts with nitrogen
      std::pair<std::size_t, std::pair<Particle_rep, Particle_rep> > p = this->make_backbone(residue_info, S, c_alpha, 1);
      n += p.first;
      std::pair<bool, Particle_rep> oxygen = this->make_atom(residue_info, S, "O", 1);
      // TODO : Make atom always return false on the first element of the pair...
      n += oxygen.first ? 1 : 0;
      // TODO : too obscure, not documented : returns nitrogen and carbon in a pair, p.second.second refers to the carbon atom, second.first refers to the nitrogen atom.
      S.add_bond(p.second.second, oxygen.second, Molecular_covalent_structure::DOUBLE_BOND);
      if(this->m_coarse_level < 1) {
        //TODO : to handle has_atom cannot be answered anymore
        // TODO : initially one could read the following, since we are building upon resids we cannot know whether there is only one H or several
        // For proline, H1 goes away to form a bond with the carbon atom of the sidechain
        // Hydrogens (H1 H2 H3) are added on the nitrogen atom (p.second.first) only if ionised, since, with seqres we can't know, ionisation will have to be handled later on (same as with water molecules or embedding)
        if(std::get<1>(residue_info) != "PRO") {
          std::pair<bool, Particle_rep> h1 = this->make_atom(residue_info, S, "H1", 1);
          n += h1.first ? 1 : 0;
          S.add_bond(p.second.first, h1.second);
        }
        //clb. if ionised H2 and H3, otherwise, because nitrogen first on the first residue
        std::pair<bool, Particle_rep> h2 = this->make_atom(residue_info, S, "H2", 1);
        n += h2.first ? 1 : 0;
        // std::pair<bool, Particle_rep> h3 = this->make_atom(residue_info, S, "H3", 1);
        // n += h3.first ? 1 : 0;
        S.add_bond(p.second.first, h2.second);
        // S.add_bond(p.second.first, h3.second);
      }

      if(this->m_coarse_level < 2) {
        n += this->make_sidechain(residue_info, S, c_alpha, 1, b);

        if(!b) { return c_alpha; }

        if(std::get<1>(residue_info) == "PRO") {
          std::pair<bool, Particle_rep> cd = typename Particle_info_traits::Finder()(S, std::get<2>(residue_info)[0], std::get<0>(residue_info), "CD");
          S.add_bond(p.second.first, cd.second);
        }
      }

      return p.second.second;
    }

    template <class Molecular_covalent_structure>
    template <class Residue_info>
    std::pair<typename T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::Particle_rep, typename T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::Particle_rep>
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_residue(const Residue_info& residue_info, Molecular_covalent_structure& S, bool& b) const {
      std::size_t n = 0;
      Particle_rep c_alpha;
      std::pair<std::size_t, std::pair<Particle_rep, Particle_rep> > p = this->make_backbone(residue_info, S, c_alpha);
      n += p.first;
      std::pair<bool, Particle_rep> oxygen = this->make_atom(residue_info, S, "O");
      n += oxygen.first ? 1 : 0;
      S.add_bond(p.second.second, oxygen.second, Molecular_covalent_structure::DOUBLE_BOND);

      if (this->m_coarse_level < 1) {
        if (std::get<1>(residue_info) != "PRO") {
          std::pair<bool, Particle_rep> h = this->make_atom(residue_info, S, "H");
          n += h.first ? 1 : 0;
          S.add_bond(p.second.first, h.second);
        }
      }

      if(this->m_coarse_level < 2) {
        n += this->make_sidechain(residue_info, S, c_alpha, 0, b);

        if(!b) { return std::make_pair(c_alpha, c_alpha); }

        if(std::get<1>(residue_info) == "PRO") {
          std::pair<bool, Particle_rep> cd = typename Particle_info_traits::Finder()(S, std::get<2>(residue_info)[0], std::get<0>(residue_info), "CD");
          S.add_bond(p.second.first, cd.second);
        }
      }

      return p.second;
    }

    template <class Molecular_covalent_structure>
    template <class Residue_info>
    typename T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::Particle_rep
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_last_residue(const Residue_info& residue_info, Molecular_covalent_structure& S, bool& b) const
    {
      std::cerr << "MAKING LAST RESIDUE" << std::endl;
      std::size_t count = 0;
      //Special case when the last residue is NME in atomic representation (with or without hydrogens)
      if(this->m_coarse_level < 2 && std::get<1>(residue_info) == "NME") {

        std::pair<bool, Particle_rep> n = this->make_atom(residue_info, S, "N");
        count += n.first ? 1 : 0;
        std::pair<bool, Particle_rep> ch3 = this->make_atom(residue_info, S, "CH3");
        count += ch3.first ? 1 : 0;
        S.add_bond(n.second, ch3.second);

        if(this->m_coarse_level == 0) {
          std::pair<bool, Particle_rep> h = this->make_atom(residue_info, S, "H");
          count += h.first ? 1 : 0;
          std::pair<bool, Particle_rep> hh1 = this->make_atom(residue_info, S, "HH31");
          count += hh1.first ? 1 : 0;
          std::pair<bool, Particle_rep> hh2 = this->make_atom(residue_info, S, "HH32");
          count += hh2.first ? 1 : 0;
          std::pair<bool, Particle_rep> hh3 = this->make_atom(residue_info, S, "HH33");
          count += hh3.first ? 1 : 0;
          S.add_bond(n.second, h.second);
          S.add_bond(ch3.second, hh1.second);
          S.add_bond(ch3.second, hh2.second);
          S.add_bond(ch3.second, hh3.second);
        }

        return n.second;
      }

      Particle_rep c_alpha;
      std::pair<std::size_t, std::pair<Particle_rep, Particle_rep> > p = this->make_backbone(residue_info, S, c_alpha, -1);
      count += p.first;
      if(this->m_coarse_level < 2) {
        std::pair<bool, Particle_rep> ot1 = this->make_atom(residue_info, S, "O", -1);
        count += ot1.first ? 1 : 0;
        std::pair<bool, Particle_rep> ot2 = this->make_atom(residue_info, S, "OXT", -1);
        count += ot2.first ? 1 : 0;
        S.add_bond(p.second.second, ot1.second, Molecular_covalent_structure::DOUBLE_BOND);
        S.add_bond(p.second.second, ot2.second);

        if(this->m_coarse_level < 1) {
          if(std::get<1>(residue_info) != "PRO") {
            std::pair<bool, Particle_rep> h = this->make_atom(residue_info, S, "H", -1);
            count += h.first ? 1 : 0;
            S.add_bond(p.second.first, h.second);
          }
        }
        count += this->make_sidechain(residue_info, S, c_alpha, -1, b);

        if(!b) { return c_alpha; }

        if(std::get<1>(residue_info) == "PRO") {
          std::pair<bool, Particle_rep> cd = typename Particle_info_traits::Finder()(S, std::get<2>(residue_info)[0], std::get<0>(residue_info), "CD");
          S.add_bond(p.second.first, cd.second);
        }
      }
      return p.second.first;
    }

    template <class Molecular_covalent_structure>
    template <class Residue_info>
    bool
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    make_residues(const std::vector<Residue_info>& residue_infos, Molecular_covalent_structure& S) const {

      bool b = true;

      //TODO ensure at least one residue id
      // std::cerr << "residue_infos.size() " << residue_infos.size() << std::endl;
      // Suppose residues from the seqres can't be water

      // Particle_rep c =
      this->make_first_residue(residue_infos[0], S, b);
      //TODO write the loop in a nicer fashion
      auto residue_info = residue_infos.begin();
      ++residue_info;
      auto last_residue = residue_infos.end();
      --last_residue;
      while (residue_info != last_residue) {
        this->make_residue((*residue_info), S, b);
        ++residue_info;
      }
      this->make_last_residue((*last_residue), S, b);

      return b;
    }

    template <class Molecular_covalent_structure>
    template <class Residue>
    bool 
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    has_atom(Residue& residue, const std::string& atom_name) const {
      for(typename Residue::Atoms_const_iterator it = residue.atoms_begin(); it != residue.atoms_end(); it++) {
        if((*it).atom_name().compare(atom_name) == 0) {
          return true;
        }
      }
      return false;      
    }

    template <class Molecular_covalent_structure>
    template <class Residue>
    bool 
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    check_residue_distance(Residue& r1, Residue& r2) const {
      if(this->m_coarse_level > 1) {
        return true;
      }
      const typename Residue::Atom* c = NULL;
      for(typename Residue::Atoms_const_iterator it = r1.atoms_begin(); it != r1.atoms_end(); it++) {
        if((*it).atom_name().compare("C") == 0) {
          c = &*it;
        }
      }
      const typename Residue::Atom* n = NULL;
      for(typename Residue::Atoms_const_iterator it = r2.atoms_begin(); it != r2.atoms_end(); it++) {
        if((*it).atom_name().compare("N") == 0) {
          n = &*it;
        }
      }

      if(c == nullptr || n == nullptr) {
        return true;
      }


      double x = c->x() - n->x();
      double y = c->y() - n->y();
      double z = c->z() - n->z();

      return x*x + y*y + z*z < this->m_squared_max_bond_distance;

    }
    
    template <class Molecular_covalent_structure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    check_embedded_particles(Residue& residue, std::size_t n, Molecular_covalent_structure& S)const
    {
      if(this->m_coarse_level >= 3)
        return;
      if(this->m_coarse_level == 2)
      {
        if(n < 1)
          std::cerr << "Warning : C-alpha atom not embedded for residue " << residue.residue_name() << residue.residue_sequence_number() << " in chain " << residue.chain().chain_identifier() << std::endl;
        assert(n == 1);
        return;
      }

      std::vector<typename Residue::Atom*> missings;
      for(typename Residue::Atoms_iterator it = residue.atoms_begin(); it != residue.atoms_end(); it++){
        std::pair<bool, Particle_rep> p = typename Particle_info_traits::Finder()(S, residue.chain().chain_identifier(), residue.residue_sequence_number(), residue.insertion_code(), (*it).atom_name());
        if(!p.first)
        {
          std::cerr << "Warning : atom " << (*it).atom_name() << " " << (*it).atom_serial_number() << " of residue " << residue.residue_name() << residue.residue_sequence_number() << " in chain " << residue.chain().chain_identifier() << " is not represented in the covalent structure due to erroneous name in input file" << std::endl;
          assert(false);
        }
        else
        {
          if(!S.is_embedded(p.second) && (this->m_coarse_level == 0 || (*it).element().compare("H") != 0)){
            std::cerr << "Warning : atom " << (*it).atom_name() << " " << (*it).atom_serial_number() << " of residue " << residue.residue_name() << residue.residue_sequence_number() << " in chain " << residue.chain().chain_identifier() << " is defined in the original model but cannot embedded in the covalent structure" << std::endl;
            assert(false);
          }
        }
      }
    }

    template <class Molecular_covalent_structure>
    template <class Residue_info>
    void
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    operator()(const std::map<std::string, std::vector<Residue_info>>& chain_residue_info, Molecular_covalent_structure& S) const {
      // For each chain
      for(auto& residue_infos : chain_residue_info) {
        // auto& chain_id = residue_infos.first;
        // std::cerr << chain_id;
        // for (auto& residue_info : residue_infos.second) {
        //   std::cerr << " " << std::get<0>(residue_info) << " " << std::get<1>(residue_info);
        // }
        // std::cerr << std::endl;

        this->make_residues(residue_infos.second, S);
      }

      return ;
    }


    template <class Molecular_covalent_structure>
    template <class Residue_info>
    typename T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::Particle_rep
    T_Molecular_covalent_structure_builder_for_proteins<Molecular_covalent_structure>::
    add_water(const Residue_info& residue_info, Molecular_covalent_structure& S) const {
      std::pair<bool, Particle_rep> o = this->make_atom(residue_info, S, "O");
      if(this->m_coarse_level < 1) {
        std::pair<bool, Particle_rep> h1 = this->make_atom(residue_info, S, "H1");
        std::pair<bool, Particle_rep> h2 = this->make_atom(residue_info, S, "H2");
        S.add_bond(o.second, h1.second);
        S.add_bond(o.second, h2.second);
      }
      return o.second;
    }
    
  }//end namespace CSB
}//end namespace SBL
