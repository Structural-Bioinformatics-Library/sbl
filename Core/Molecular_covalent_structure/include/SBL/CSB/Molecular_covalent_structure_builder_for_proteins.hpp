// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
// Contact       : sbl-contact@inria.fr
//                
//

#ifndef _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_BUILDER_FOR_PROTEINS_HPP_
#define _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_BUILDER_FOR_PROTEINS_HPP_

/**
   \file Molecular_covalent_structure_builder_for_proteins.hpp
   \brief Builds a covalent structure from a given molecular structure.
   \author Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> : 

   <b>External Dependency list</b> : 

*/

#ifndef _STL_LIST_
#define _STL_LIST_
#include <list>
#endif

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

#ifndef _SBL_CSB_MOLECULAR_COVALENT_STRUCTURE_HPP_
#include <SBL/CSB/Molecular_covalent_structure.hpp>
#endif

namespace SBL
{

  namespace CSB
  {

    //List of classes
    template <class CovalentStructure> class T_Molecular_covalent_structure_builder_for_proteins;

    /**
       \sbl_add_package_main_class{Molecular_covalent_structure, T_Molecular_covalent_structure_builder_for_proteins,
       Builds a covalent structure from a given structure.,

       \details Builds a covalent structure from a given structure. It
       can handle different level of coarse graining\, where vertices
       may represent any atom\, heavy atom or residues. The input is a
       map from chain identifiers to list of pairs (res_id\, res_name)
       representing the residues.

       \tparam CovalentStructure Representation of a covalent structure of a conformation.

       }
    */
    template <class CovalentStructure>
    class T_Molecular_covalent_structure_builder_for_proteins
    {

    public:

      typedef T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure> Self;

      typedef typename CovalentStructure::Particle_info                               Particle_info;
      
      typedef T_Particle_info_traits<Particle_info>                                   Particle_info_traits;
      
      typedef typename Particle_info_traits::Builder                                  Particle_info_builder;

      typedef typename CovalentStructure::Particle_rep                                Particle_rep;
      
    private:

      //Level of coarse graining the structure : 0 for none, 1 for
      //only heavy atoms, 2 for one vertex per residue, 3 martini coarse grain.
      unsigned              m_coarse_level;

      Particle_info_builder m_info_builder;
      
    public:
      
      inline T_Molecular_covalent_structure_builder_for_proteins(unsigned coarse_level = 0);

    private:

      template <class Residue>
      inline void make_glycine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const;
            
      template <class Residue>
      inline void make_alanine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const;
      
      template <class Residue>      
      inline void make_serine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const;
      
      template <class Residue>      
      inline void make_threonine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const;
      
      template <class Residue>      
      inline void make_cysteine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const;
      
      template <class Residue>      
      inline void make_valine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const;
      
      template <class Residue>      
      inline void make_leucine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const;
      
      template <class Residue>      
      inline void make_isoleucine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const;
      
      template <class Residue>      
      inline void make_methionine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const;
      
      template <class Residue>      
      inline void make_proline(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const;
      
      template <class Residue>      
      inline void make_phenylalanine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const;
      
      template <class Residue>      
      inline void make_tyrosine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const;
      
      template <class Residue>      
      inline void make_tryptophan(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const;
      
      template <class Residue>      
      inline void make_aspartic_acid(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const;
      
      template <class Residue>      
      inline void make_glutamic_acid(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const;
      
      template <class Residue>      
      inline void make_asparagine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const;
      
      template <class Residue>      
      inline void make_glutamine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const;
      
      template <class Residue>      
      inline void make_histidine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const;
      
      template <class Residue>      
      inline void make_lysine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const;
      
      template <class Residue>      
      inline void make_arginine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const;
      
      template <class Residue>      
      inline void make_asx(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const;
      
      template <class Residue>      
      inline void make_glx(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const;
      
      template <class Residue>
      inline void make_sidechain(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter = "")const;
      
      template <class Residue>      
      inline std::pair<Particle_rep, Particle_rep> make_backbone(const Residue& residue, CovalentStructure& S, Particle_rep& c_alpha, bool is_first, bool is_last)const;
            
      template <class Residue>
      inline std::pair<Particle_rep, Particle_rep> make_martini(const Residue& residue, CovalentStructure& S)const;
      
      template <class Residue>
      inline Particle_rep make_first_residue(const Residue& residue, CovalentStructure& S)const;
      
      template <class Residue>
      inline std::pair<Particle_rep, Particle_rep> make_residue(const Residue& residue, CovalentStructure& S)const;
      
      template <class Residue>
      inline Particle_rep make_last_residue(const Residue& residue, CovalentStructure& S)const;

      template <class InputIterator>
      inline void make_residues(InputIterator begin, InputIterator end, CovalentStructure& S)const;
      
    public:

      //! Builds the covalent structure from a structure, that is a
      //! map from chain ids to a collection of residues, them selves
      //! represented by pairs of id / name.
      template <class Structure>
      inline void operator()(const Structure& structure, CovalentStructure& S)const;

      //! Adds a water molecule to the covalent structure and returns
      //! the oxygen / HOH particle.
      template <class Residue>
      inline Particle_rep add_water(const Residue& residue, CovalentStructure& S)const;
      
    };//end class T_Molecular_covalent_structure_builder_for_proteins
          
    template <class CovalentStructure>
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    T_Molecular_covalent_structure_builder_for_proteins(unsigned coarse_level)
      : m_coarse_level(coarse_level)
    {
    }
    
    template <class CovalentStructure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_glycine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const
    {
      if(this->m_coarse_level > 0)
	return;
      
      Particle_rep ha1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HA1"));
      Particle_rep ha2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HA2"));
      S.add_bond(c_alpha, ha1);
      S.add_bond(c_alpha, ha2);
    }
      
    template <class CovalentStructure>
    template <class Residue>    
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_alanine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const
    {
      if(this->m_coarse_level == 3)
	return;
      
      Particle_rep c_beta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CB"));
      S.add_bond(c_alpha, c_beta);
      
      if(this->m_coarse_level > 0)
	return;
      
      Particle_rep ha = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HA"));
      Particle_rep hb1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB1"));
      Particle_rep hb2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB2"));
      Particle_rep hb3 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB3"));
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(c_beta, hb3);
    }
      
    template <class CovalentStructure>
    template <class Residue>    
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_serine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const
    {
      if(this->m_coarse_level == 3)
	{
	  Particle_rep p1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "P1-SER-1"));
	  S.add_bond(c_alpha, p1);
	  return;
	}
      
      Particle_rep c_beta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CB"));
      Particle_rep o_gamma = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "OG"));
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, o_gamma);
      
      if(this->m_coarse_level > 0)
	return;
      Particle_rep ha = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HA"));
      Particle_rep hb1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB1"));
      Particle_rep hb2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB2"));
      Particle_rep hg = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG"));
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(o_gamma, hg);
    }
      
    template <class CovalentStructure>
    template <class Residue>    
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_threonine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const
    {
      if(this->m_coarse_level == 3)
	{
	  Particle_rep p1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "P1-THR-1"));
	  S.add_bond(c_alpha, p1);
	  return;
	}

      Particle_rep c_beta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CB"));
      Particle_rep c_gamma_2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CG2"));
      Particle_rep o_gamma_1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "OG1"));
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma_2);
      S.add_bond(c_beta, o_gamma_1);
      if(this->m_coarse_level > 0)
	return;
      
      Particle_rep ha = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HA"));
      Particle_rep hb = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB"));
      Particle_rep hg21 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG21"));
      Particle_rep hg22 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG22"));
      Particle_rep hg23 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG23"));
      Particle_rep hg1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG1"));
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb);
      S.add_bond(c_gamma_2, hg21);
      S.add_bond(c_gamma_2, hg22);
      S.add_bond(c_gamma_2, hg23);
      S.add_bond(o_gamma_1, hg1);
    }
      
    template <class CovalentStructure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_cysteine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const
    {
      if(this->m_coarse_level == 3)
	{
	  Particle_rep p1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "C5-CYS-1"));
	  S.add_bond(c_alpha, p1);
	  return;
	}
      
      Particle_rep c_beta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CB"));
      Particle_rep s_gamma = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "SG"));
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, s_gamma);
      
      if(this->m_coarse_level > 0)
	return;
      Particle_rep ha = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HA"));
      Particle_rep hb1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB1"));
      Particle_rep hb2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB2"));
      Particle_rep hg = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG"));
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(s_gamma, hg);
    }
      
    template <class CovalentStructure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_valine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const
    {
      if(this->m_coarse_level == 3)
	{
	  Particle_rep p1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "C2-VAL-1"));
	  S.add_bond(c_alpha, p1);
	  return;
	}
      
      Particle_rep c_beta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CB"));
      Particle_rep c_gamma_1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CG1"));
      Particle_rep c_gamma_2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CG2"));
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma_1);
      S.add_bond(c_beta, c_gamma_2);
      
      if(this->m_coarse_level > 0)
	return;
      Particle_rep ha = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HA"));
      Particle_rep hb = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB"));
      Particle_rep hg11 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG11"));
      Particle_rep hg12 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG12"));
      Particle_rep hg13 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG13"));
      Particle_rep hg21 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG21"));
      Particle_rep hg22 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG22"));
      Particle_rep hg23 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG23"));
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb);
      S.add_bond(c_gamma_1, hg11);
      S.add_bond(c_gamma_1, hg12);
      S.add_bond(c_gamma_1, hg13);
      S.add_bond(c_gamma_2, hg21);
      S.add_bond(c_gamma_2, hg22);
      S.add_bond(c_gamma_2, hg23);
    }
      
    template <class CovalentStructure>
    template <class Residue>    
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_leucine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const
    {
      if(this->m_coarse_level == 3)
	{
	  Particle_rep p1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "C1-LEU-1"));
	  S.add_bond(c_alpha, p1);
	  return;
	}
      
      Particle_rep c_beta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CB"));
      Particle_rep c_gamma = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CG"));
      Particle_rep c_delta_1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CD1"));
      Particle_rep c_delta_2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CD2"));
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, c_delta_1);
      S.add_bond(c_gamma, c_delta_2);
      
      if(this->m_coarse_level > 0)
	return;
      Particle_rep ha = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HA"));
      Particle_rep hb1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB1"));
      Particle_rep hb2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB2"));
      Particle_rep hg = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG"));
      Particle_rep hd11 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HD11"));
      Particle_rep hd12 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HD12"));
      Particle_rep hd13 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HD13"));
      Particle_rep hd21 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HD21"));
      Particle_rep hd22 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HD22"));
      Particle_rep hd23 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HD23"));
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
    }
      
    template <class CovalentStructure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_isoleucine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const
    {
      if(this->m_coarse_level == 3)
	{
	  Particle_rep p1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "C1-ISO-1"));
	  S.add_bond(c_alpha, p1);
	  return;
	}
      
      Particle_rep c_beta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CB"));
      Particle_rep c_gamma_2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CG2"));
      Particle_rep c_gamma_1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CG1"));
      Particle_rep c_delta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CD1"));
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma_1);
      S.add_bond(c_gamma_1, c_delta);
      S.add_bond(c_beta, c_gamma_2);
      
      if(this->m_coarse_level > 0)
	return;
      Particle_rep ha = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HA"));
      Particle_rep hb = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB"));
      Particle_rep hg21 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG21"));
      Particle_rep hg22 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG22"));
      Particle_rep hg23 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG23"));
      Particle_rep hg11 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG11"));
      Particle_rep hg12 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG12"));
      Particle_rep hd1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HD1"));
      Particle_rep hd2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HD2"));
      Particle_rep hd3 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HD3"));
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
    }
      
    template <class CovalentStructure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_methionine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const
    {
      if(this->m_coarse_level == 3)
	{
	  Particle_rep p1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "C5-MET-1"));
	  S.add_bond(c_alpha, p1);
	  return;
	}
      
      Particle_rep c_beta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CB"));
      Particle_rep c_gamma = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CG"));
      Particle_rep s_delta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "SD"));
      Particle_rep c_epsilon = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CE"));
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, s_delta);
      S.add_bond(s_delta, c_epsilon);
      
      if(this->m_coarse_level > 0)
	return;
      Particle_rep ha = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HA"));
      Particle_rep hb1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB1"));
      Particle_rep hb2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB2"));
      Particle_rep hg1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG1"));
      Particle_rep hg2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG2"));
      Particle_rep he1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HE1"));
      Particle_rep he2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HE2"));
      Particle_rep he3 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HE3"));
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(c_gamma, hg1);
      S.add_bond(c_gamma, hg2);
      S.add_bond(c_epsilon, he1);
      S.add_bond(c_epsilon, he2);
      S.add_bond(c_epsilon, he3);
    }
      
    template <class CovalentStructure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_proline(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const
    {
      if(this->m_coarse_level == 3)
	{
	  Particle_rep p1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "C2-PRO-1"));
	  S.add_bond(c_alpha, p1);
	  return;
	}
      
      Particle_rep c_beta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CB"));
      Particle_rep c_gamma = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CG"));
      Particle_rep c_delta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CD"));
      Particle_rep c_epsilon = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CE"));
      Particle_rep n_zeta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "NZ"));
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, c_delta);
      S.add_bond(c_delta, c_epsilon);
      S.add_bond(c_epsilon, n_zeta);
      S.add_bond(n_zeta, c_beta);
      
      if(this->m_coarse_level > 0)
	return;
      Particle_rep ha = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HA"));
      Particle_rep hb = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB"));
      Particle_rep hg1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG1"));
      Particle_rep hg2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG2"));
      Particle_rep hd1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HD1"));
      Particle_rep hd2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HD2"));
      Particle_rep he1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HE1"));
      Particle_rep he2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HE2"));
      Particle_rep hz = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HZ"));
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb);
      S.add_bond(c_gamma, hg1);
      S.add_bond(c_gamma, hg2);
      S.add_bond(c_delta, hd1);
      S.add_bond(c_delta, hd2);
      S.add_bond(c_epsilon, he1);
      S.add_bond(c_epsilon, he2);
      S.add_bond(n_zeta, hz);
    }
      
    template <class CovalentStructure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_phenylalanine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const
    {
      if(this->m_coarse_level == 3)
	{
	  Particle_rep p1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "SC4-PHE-1"));
	  Particle_rep p2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "SC4-PHE-2"));
	  Particle_rep p3 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "SC4-PHE-3"));
	  S.add_bond(c_alpha, p1);
	  S.add_bond(p1, p2);
	  S.add_bond(p1, p3);
	  S.add_bond(p2, p3);
	  return;
	}
      
      Particle_rep c_beta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CB"));
      Particle_rep c_gamma = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CG"));
      Particle_rep c_delta_1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CD1"));
      Particle_rep c_delta_2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CD2"));
      Particle_rep c_epsilon_1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CE1"));
      Particle_rep c_epsilon_2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CE2"));
      Particle_rep c_zeta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CZ"));
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, c_delta_1, CovalentStructure::DOUBLE_BOND);
      S.add_bond(c_gamma, c_delta_2);
      S.add_bond(c_delta_1, c_epsilon_1);
      S.add_bond(c_delta_2, c_epsilon_2, CovalentStructure::DOUBLE_BOND);
      S.add_bond(c_epsilon_1, c_zeta, CovalentStructure::DOUBLE_BOND);
      S.add_bond(c_epsilon_2, c_zeta);
      
      if(this->m_coarse_level > 0)
	return;
      Particle_rep ha = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HA"));
      Particle_rep hb1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB1"));
      Particle_rep hb2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB2"));
      Particle_rep hd1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HD1"));
      Particle_rep hd2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HD2"));
      Particle_rep he1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HE1"));
      Particle_rep he2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HE2"));
      Particle_rep hz = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HZ"));
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(c_delta_1, hd1);
      S.add_bond(c_delta_2, hd2);
      S.add_bond(c_epsilon_1, he1);
      S.add_bond(c_epsilon_2, he2);
      S.add_bond(c_zeta, hz);
    }
      
    template <class CovalentStructure>   
    template <class Residue>     
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_tyrosine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const
    {
      if(this->m_coarse_level == 3)
	{
	  Particle_rep p1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "SC4-TYR-1"));
	  Particle_rep p2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "SC4-TYR-2"));
	  Particle_rep p3 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "SP1-TYR-3"));
	  S.add_bond(c_alpha, p1);
	  S.add_bond(p1, p2);
	  S.add_bond(p1, p3);
	  S.add_bond(p2, p3);
	  return;
	}
      
      Particle_rep c_beta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CB"));
      Particle_rep c_gamma = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CG"));
      Particle_rep c_delta_1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CD1"));
      Particle_rep c_delta_2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CD2"));
      Particle_rep c_epsilon_1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CE1"));
      Particle_rep c_epsilon_2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CE2"));
      Particle_rep o_heta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "OH"));
      Particle_rep c_zeta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CZ"));
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, c_delta_1, CovalentStructure::DOUBLE_BOND);
      S.add_bond(c_gamma, c_delta_2);
      S.add_bond(c_delta_1, c_epsilon_1);
      S.add_bond(c_delta_2, c_epsilon_2, CovalentStructure::DOUBLE_BOND);
      S.add_bond(c_epsilon_1, c_zeta, CovalentStructure::DOUBLE_BOND);
      S.add_bond(c_epsilon_2, c_zeta);
      S.add_bond(c_zeta, o_heta);
      
      if(this->m_coarse_level > 0)
	return;
      Particle_rep ha = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HA"));
      Particle_rep hb1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB1"));
      Particle_rep hb2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB2"));
      Particle_rep hd1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HD1"));
      Particle_rep hd2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HD2"));
      Particle_rep hh = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HH"));
      Particle_rep he1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HE1"));
      Particle_rep he2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HE2"));
      Particle_rep hz = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HZ"));
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(c_delta_1, hd1);
      S.add_bond(c_delta_2, hd2);
      S.add_bond(c_epsilon_1, he1);
      S.add_bond(c_epsilon_2, he2);
      S.add_bond(o_heta, hh);
      S.add_bond(c_zeta, hz);
    }
      
    template <class CovalentStructure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_tryptophan(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const
    {
      if(this->m_coarse_level == 3)
	{
	  Particle_rep p1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "SC4-TRP-1"));
	  Particle_rep p2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "SP1-TRP-2"));
	  Particle_rep p3 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "SC4-TRP-3"));
	  Particle_rep p4 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "SC4-TRP-4"));
	  S.add_bond(c_alpha, p1);
	  S.add_bond(p1, p2);
	  S.add_bond(p1, p3);
	  S.add_bond(p2, p3);
	  S.add_bond(p2, p4);
	  S.add_bond(p3, p4);
	  return;
	}
      
      Particle_rep c_beta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CB"));
      Particle_rep c_gamma = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CG"));
      Particle_rep c_delta_1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CD1"));
      Particle_rep n_epsilon_1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "NE1"));
      Particle_rep c_delta_2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CD2"));
      Particle_rep c_epsilon_2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CE2"));
      Particle_rep c_epsilon_3 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CE3"));
      Particle_rep c_zeta_2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CZ2"));
      Particle_rep c_zeta_3 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CZ3"));
      Particle_rep c_heta_2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CH2"));
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, c_delta_1, CovalentStructure::DOUBLE_BOND);
      S.add_bond(c_gamma, c_delta_2);
      S.add_bond(c_delta_1, n_epsilon_1);
      S.add_bond(c_delta_2, c_epsilon_3);
      S.add_bond(c_delta_2, c_epsilon_2, CovalentStructure::DOUBLE_BOND);
      S.add_bond(c_epsilon_3, c_zeta_3, CovalentStructure::DOUBLE_BOND);
      S.add_bond(c_epsilon_2, c_zeta_2);
      S.add_bond(c_zeta_2, c_heta_2);
      S.add_bond(c_zeta_3, c_heta_2, CovalentStructure::DOUBLE_BOND);
      S.add_bond(n_epsilon_1, c_epsilon_2);
      
      if(this->m_coarse_level > 0)
	return;
      Particle_rep ha = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HA"));
      Particle_rep hb1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB1"));
      Particle_rep hb2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB2"));
      Particle_rep he1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HE1")); 
      Particle_rep hd2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HD2"));
      Particle_rep he2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HE2"));
      Particle_rep he3 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HE3"));    
      Particle_rep hz2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HZ2"));  
      Particle_rep hh2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HH2"));
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(c_delta_2, hd2);
      S.add_bond(n_epsilon_1, he1);
      S.add_bond(c_epsilon_2, he2);
      S.add_bond(c_epsilon_3, he3);
      S.add_bond(c_zeta_2, hz2);
      S.add_bond(c_heta_2, hh2);
    }
      
    template <class CovalentStructure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_aspartic_acid(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const
    {
      if(this->m_coarse_level == 3)
	{
	  Particle_rep p1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "Qa-ASP-1"));
	  S.add_bond(c_alpha, p1);
	  return;
	}
      
      Particle_rep c_beta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CB"));
      Particle_rep c_gamma = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CG"));
      Particle_rep o_delta_1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "OD1"));
      Particle_rep o_delta_2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "OD2"));
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, o_delta_1, CovalentStructure::DOUBLE_BOND);
      S.add_bond(c_gamma, o_delta_2);
      
      if(this->m_coarse_level > 0)
	return;
      Particle_rep ha = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HA"));
      Particle_rep hb1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB1"));
      Particle_rep hb2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB2"));
      Particle_rep hd2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HD2"));
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(o_delta_2, hd2);
    }
      
    template <class CovalentStructure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_glutamic_acid(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const
    {
      if(this->m_coarse_level == 3)
	{
	  Particle_rep p1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "Qa-GLU-1"));
	  S.add_bond(c_alpha, p1);
	  return;
	}
      
      Particle_rep c_beta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CB"));
      Particle_rep c_gamma = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CG"));
      Particle_rep c_delta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CD"));
      Particle_rep o_epsilon_1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "OE1"));
      Particle_rep o_epsilon_2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "OE2"));
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, c_delta);
      S.add_bond(c_delta, o_epsilon_1, CovalentStructure::DOUBLE_BOND);
      S.add_bond(c_delta, o_epsilon_2);
      
      if(this->m_coarse_level > 0)
	return;
      Particle_rep ha = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HA"));
      Particle_rep hb1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB1"));
      Particle_rep hb2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB2"));
      Particle_rep hg1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG1"));
      Particle_rep hg2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG2"));
      Particle_rep he2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HE2"));
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(c_gamma, hg1);
      S.add_bond(c_gamma, hg2);
      S.add_bond(o_epsilon_2, he2);
    }
      
    template <class CovalentStructure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_asparagine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const
    {
      if(this->m_coarse_level == 3)
	{
	  Particle_rep p1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "P5-ASP-1"));
	  S.add_bond(c_alpha, p1);
	  return;
	}
      
      Particle_rep c_beta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CB"));
      Particle_rep c_gamma = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CG"));
      Particle_rep o_delta_1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "OD1"));
      Particle_rep n_delta_2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "ND2"));
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, o_delta_1, CovalentStructure::DOUBLE_BOND);
      S.add_bond(c_gamma, n_delta_2);
      
      if(this->m_coarse_level > 0)
	return;
      Particle_rep ha = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HA"));
      Particle_rep hb1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB1"));
      Particle_rep hb2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB2"));
      Particle_rep hd21 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HD21"));
      Particle_rep hd22 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HD22"));
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(n_delta_2, hd21);
      S.add_bond(n_delta_2, hd22);
    }
      
    template <class CovalentStructure>  
    template <class Residue>      
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_glutamine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const
    {
      if(this->m_coarse_level == 3)
	{
	  Particle_rep p1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "P4-GLN-1"));
	  S.add_bond(c_alpha, p1);
	  return;
	}
      
      Particle_rep c_beta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CB"));
      Particle_rep c_gamma = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CG"));
      Particle_rep c_delta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CD"));
      Particle_rep o_epsilon_1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "OE1"));
      Particle_rep n_epsilon_2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "NE2"));
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, c_delta);
      S.add_bond(c_delta, o_epsilon_1, CovalentStructure::DOUBLE_BOND);
      S.add_bond(c_delta, n_epsilon_2);
      
      if(this->m_coarse_level > 0)
	return;
      Particle_rep ha = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HA"));
      Particle_rep hb1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB1"));
      Particle_rep hb2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB2"));
      Particle_rep hg1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG1"));
      Particle_rep hg2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG2"));
      Particle_rep he21 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HE21"));
      Particle_rep he22 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HE22"));
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(c_gamma, hg1);
      S.add_bond(c_gamma, hg2);
      S.add_bond(n_epsilon_2, he21);
      S.add_bond(n_epsilon_2, he22);
    }
      
    template <class CovalentStructure>  
    template <class Residue>      
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_histidine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const
    {
      if(this->m_coarse_level == 3)
	{
	  Particle_rep p1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "SC4-HIS-1"));
	  Particle_rep p2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "SP1-HIS-2"));
	  Particle_rep p3 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "SP1-HIS-3"));
	  S.add_bond(c_alpha, p1);
	  S.add_bond(p1, p2);
	  S.add_bond(p1, p3);
	  S.add_bond(p2, p3);
	  return;
	}
      
      Particle_rep c_beta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CB"));
      Particle_rep c_gamma = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CG"));
      Particle_rep n_delta_1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "ND1"));
      Particle_rep c_delta_2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CD2"));
      Particle_rep c_epsilon_1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CE1"));
      Particle_rep n_epsilon_2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "NE2"));
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, n_delta_1);
      S.add_bond(c_gamma, c_delta_2, CovalentStructure::DOUBLE_BOND);
      S.add_bond(n_delta_1, c_epsilon_1);
      S.add_bond(c_delta_2, n_epsilon_2, CovalentStructure::DOUBLE_BOND);
      
      if(this->m_coarse_level > 0)
	return;
      Particle_rep ha = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HA"));
      Particle_rep hb1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB1"));
      Particle_rep hb2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB2"));
      Particle_rep hd1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HD1"));
      Particle_rep hd2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HD2"));
      Particle_rep he1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HE1"));
      Particle_rep he2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HE2"));
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(n_delta_1, hd1);
      S.add_bond(c_delta_2, hd2);
      S.add_bond(c_epsilon_1, he1);
      S.add_bond(n_epsilon_2, he2);
    }
      
    template <class CovalentStructure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_lysine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const
    {
      if(this->m_coarse_level == 3)
	{
	  Particle_rep p1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "C3-LYS-1"));
	  Particle_rep p2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "Qd-LYS-2"));
	  S.add_bond(c_alpha, p1);
	  S.add_bond(p1, p2);
	  return;
	}
      
      Particle_rep c_beta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CB"));
      Particle_rep c_gamma = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CG"));
      Particle_rep c_delta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CD"));
      Particle_rep c_epsilon = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CE"));
      Particle_rep n_zeta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "NZ"));
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, c_delta);
      S.add_bond(c_delta, c_epsilon);
      S.add_bond(c_epsilon, n_zeta);
      
      if(this->m_coarse_level > 0)
	return;
      Particle_rep ha = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HA"));
      Particle_rep hb1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB1"));
      Particle_rep hb2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB2"));
      Particle_rep hg1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG1"));
      Particle_rep hg2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG2"));
      Particle_rep hd1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HD1"));
      Particle_rep hd2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HD2"));
      Particle_rep he1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HE1"));
      Particle_rep he2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HE2"));
      Particle_rep hz1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HZ1"));
      Particle_rep hz2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HZ2"));
      Particle_rep hz3 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HZ3"));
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
    }
      
    template <class CovalentStructure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_arginine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const
    {
      if(this->m_coarse_level == 3)
	{
	  Particle_rep p1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "P5-ARG-1"));
	  Particle_rep p2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "N0-ARG-2"));
	  S.add_bond(c_alpha, p1);
	  S.add_bond(p1, p2);
	  return;
	}
      
      Particle_rep c_beta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CB"));
      Particle_rep c_gamma = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CG"));
      Particle_rep c_delta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CD"));
      Particle_rep n_epsilon = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "NE"));
      Particle_rep c_zeta = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "CZ"));
      Particle_rep n_heta_1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "NH1"));
      Particle_rep n_heta_2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "NH2"));
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, c_delta);
      S.add_bond(c_delta, n_epsilon);
      S.add_bond(n_epsilon, c_zeta);
      S.add_bond(c_zeta, n_heta_1);
      S.add_bond(c_zeta, n_heta_2, CovalentStructure::DOUBLE_BOND);
      
      if(this->m_coarse_level > 0)
	return;
      Particle_rep ha = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HA"));
      Particle_rep hb1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB1"));
      Particle_rep hb2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HB2"));
      Particle_rep hg1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG1"));
      Particle_rep hg2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HG2"));
      Particle_rep hd1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HD1"));
      Particle_rep hd2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HD2"));
      Particle_rep he = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HE"));
      Particle_rep hh11 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HH11"));
      Particle_rep hh12 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HH12"));
      Particle_rep hh21 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HH21"));
      Particle_rep hh22 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, ter + residue.second, "HH22"));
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
    }
      
    template <class CovalentStructure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_asx(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const
    {
    }
      
    template <class CovalentStructure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_glx(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const
    {
    }
    
    template <class CovalentStructure>
    template <class Residue>    
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_sidechain(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, const std::string& ter)const
    {
      if(residue.second.compare("GLY") == 0 || residue.second.compare("G") == 0)
	this->make_glycine(chain_id, residue, S, c_alpha, ter);
      else if(residue.second.compare("ALA") == 0 || residue.second.compare("A") == 0)      
	this->make_alanine(chain_id, residue, S, c_alpha, ter);
      else if(residue.second.compare("SER") == 0 || residue.second.compare("S") == 0)        
	this->make_serine(chain_id, residue, S, c_alpha, ter);
      else if(residue.second.compare("THR") == 0 || residue.second.compare("T") == 0)        
	this->make_threonine(chain_id, residue, S, c_alpha, ter);
      else if(residue.second.compare("CYS") == 0 || residue.second.compare("C") == 0)        
	this->make_cysteine(chain_id, residue, S, c_alpha, ter);
      else if(residue.second.compare("VAL") == 0 || residue.second.compare("V") == 0)        
	this->make_valine(chain_id, residue, S, c_alpha, ter);
      else if(residue.second.compare("LEU") == 0 || residue.second.compare("L") == 0)        
	this->make_leucine(chain_id, residue, S, c_alpha, ter);
      else if(residue.second.compare("ILE") == 0 || residue.second.compare("I") == 0)        
	this->make_isoleucine(chain_id, residue, S, c_alpha, ter);
      else if(residue.second.compare("MET") == 0 || residue.second.compare("M") == 0)        
	this->make_methionine(chain_id, residue, S, c_alpha, ter);
      else if(residue.second.compare("PRO") == 0 || residue.second.compare("P") == 0)        
	this->make_proline(chain_id, residue, S, c_alpha, ter);
      else if(residue.second.compare("PHE") == 0 || residue.second.compare("F") == 0)        
	this->make_phenylalanine(chain_id, residue, S, c_alpha, ter);
      else if(residue.second.compare("TYR") == 0 || residue.second.compare("Y") == 0)        
	this->make_tyrosine(chain_id, residue, S, c_alpha, ter);
      else if(residue.second.compare("TRP") == 0 || residue.second.compare("W") == 0)        
	this->make_tryptophan(chain_id, residue, S, c_alpha, ter);
      else if(residue.second.compare("ASP") == 0 || residue.second.compare("D") == 0)        
	this->make_aspartic_acid(chain_id, residue, S, c_alpha, ter);
      else if(residue.second.compare("GLU") == 0 || residue.second.compare("E") == 0)        
	this->make_glutamic_acid(chain_id, residue, S, c_alpha, ter);
      else if(residue.second.compare("ASN") == 0 || residue.second.compare("N") == 0)        
	this->make_asparagine(chain_id, residue, S, c_alpha, ter);
      else if(residue.second.compare("GLN") == 0 || residue.second.compare("Q") == 0)        
	this->make_glutamine(chain_id, residue, S, c_alpha, ter);
      else if(residue.second.compare("HIS") == 0 || residue.second.compare("H") == 0)        
	this->make_histidine(chain_id, residue, S, c_alpha, ter);
      else if(residue.second.compare("LYS") == 0 || residue.second.compare("K") == 0)        
	this->make_lysine(chain_id, residue, S, c_alpha, ter);
      else if(residue.second.compare("ARG") == 0 || residue.second.compare("R") == 0)
	this->make_arginine(chain_id, residue, S, c_alpha, ter);
      // //Case of coarse graining level 2 only
      // else if(residue.second.compare("ASX") == 0 || residue.second.compare("B") == 0)
      // 	this->make_asx(chain_id, residue, S, c_alpha, ter);
      // else if(residue.second.compare("GLX") == 0 || residue.second.compare("Z") == 0)
      // 	this->make_glx(chain_id, residue, S, c_alpha, ter);	
    }
    
    template <class CovalentStructure>
    template <class Residue>    
    std::pair<typename T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::Particle_rep,
	      typename T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::Particle_rep>
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_backbone(const Residue& residue, CovalentStructure& S, Particle_rep& c_alpha, bool is_first, bool is_last)const
    {
      
      if(this->m_coarse_level > 1)
	{
	  c_alpha = S.add_particle(this->m_info_builder(S, chain_id, residue.first, residue.second, "CA"));
	  return std::make_pair(c_alpha, c_alpha);
	}

      std::string resname = residue.second;
      if(is_first)
	resname = "N" + resname;
      if(is_last)
	resname = "C" + resname;
      Particle_rep nitrogen = S.add_particle(this->m_info_builder(S, chain_id, residue.first, resname, "N"));
      c_alpha = S.add_particle(this->m_info_builder(S, chain_id, residue.first, resname, "CA"));
      Particle_rep carbon = S.add_particle(this->m_info_builder(S, chain_id, residue.first, resname, "C"));
      
      S.add_bond(nitrogen, c_alpha);
      S.add_bond(c_alpha, carbon);

      return std::make_pair(nitrogen, carbon);
    }
    
    template <class CovalentStructure>
    template <class Residue>    
    std::pair<typename T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::Particle_rep,
	      typename T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::Particle_rep>
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_martini(const Residue& residue, CovalentStructure& S)const
    {
      //Make backbone particle
      std::string atom_name;
      if(residue.second.compare("ALA") == 0 || residue.second.compare("A") == 0)
	atom_name = "P4-ALA-0";
      else
	atom_name = "P5-" + residue.second + "-0";
      Particle_rep bb = S.add_particle(this->m_info_builder(S, chain_id, residue.first, residue.second, atom_name));

      this->make_sidechain(chain_id, residue, S, bb);
      return std::make_pair(bb, bb);
    }
        
    template <class CovalentStructure>
    template <class Residue>    
    typename T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::Particle_rep
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_first_residue(const Residue& residue, CovalentStructure& S)const
    {
      if(this->m_coarse_level == 3)
	return this->make_martini(chain_id, residue, S).first;

      //Special case when the first residue is ACE in atomic representation (with or without hydrogens)
      if(this->m_coarse_level < 2 && residue.second.compare("ACE") == 0)
	{
	  Particle_rep ch3 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, residue.second, "CH3"));
	  Particle_rep c = S.add_particle(this->m_info_builder(S, chain_id, residue.first, residue.second, "C"));
	  Particle_rep o = S.add_particle(this->m_info_builder(S, chain_id, residue.first, residue.second, "O"));
	  S.add_bond(ch3, c);
	  S.add_bond(c, o, CovalentStructure::DOUBLE_BOND);

	  if(this->m_coarse_level == 0)
	    {
	      Particle_rep hh1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, residue.second, "HH31"));
	      Particle_rep hh2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, residue.second, "HH32"));
	      Particle_rep hh3 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, residue.second, "HH33"));
	      S.add_bond(ch3, hh1);
	      S.add_bond(ch3, hh2);
	      S.add_bond(ch3, hh3);
	    }

	  return c;
	}
      
      Particle_rep c_alpha;
      std::pair<Particle_rep, Particle_rep> p = this->make_backbone(chain_id, residue, S, c_alpha, true, false);
      Particle_rep oxygen = S.add_particle(this->m_info_builder(S, chain_id, residue.first, "N" + residue.second, "O"));
      S.add_bond(p.second, oxygen, CovalentStructure::DOUBLE_BOND);
      if(this->m_coarse_level < 1)
	{
	  Particle_rep h1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, "N" + residue.second, "H1"));
	  Particle_rep h2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, "N" + residue.second, "H2"));
	  Particle_rep h3 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, "N" + residue.second, "H3"));
	  S.add_bond(p.first, h1);
	  S.add_bond(p.first, h2);
	  S.add_bond(p.first, h3);
	}
      
      if(this->m_coarse_level < 2)
	this->make_sidechain(chain_id, residue, S, c_alpha, "N");       
      return p.second;
    }
    
    template <class CovalentStructure>
    template <class Residue>    
    std::pair<typename T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::Particle_rep,
	      typename T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::Particle_rep>
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_residue(const Residue& residue, CovalentStructure& S)const
    {

      if(this->m_coarse_level == 3)
	return this->make_martini(chain_id, residue, S);
      
      Particle_rep c_alpha;
      std::pair<Particle_rep, Particle_rep> p = this->make_backbone(chain_id, residue, S, c_alpha, false, false);
      Particle_rep oxygen = S.add_particle(this->m_info_builder(S, chain_id, residue.first, residue.second, "O"));
      S.add_bond(p.second, oxygen, CovalentStructure::DOUBLE_BOND);
            
      if(this->m_coarse_level < 1)
	{
	  Particle_rep h = S.add_particle(this->m_info_builder(S, chain_id, residue.first, residue.second, "H"));
	  S.add_bond(p.first, h);
	}
      if(this->m_coarse_level < 2)
	this->make_sidechain(chain_id, residue, S, c_alpha);
      return p;
    }
    
    template <class CovalentStructure>
    template <class Residue>    
    typename T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::Particle_rep
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_last_residue(const Residue& residue, CovalentStructure& S)const
    {
      if(this->m_coarse_level == 3)
	return this->make_martini(residue, S).first;
      
      //Special case when the last residue is NME in atomic representation (with or without hydrogens)
      if(this->m_coarse_level < 2 && residue.residue_name().compare("NME") == 0)
	{
	  Particle_rep n = S.add_particle(this->m_info_builder(S, chain_id, residue.first, residue.second, "N"));
	  Particle_rep ch3 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, residue.second, "CH3"));
	  S.add_bond(n, ch3);

	  if(this->m_coarse_level == 0)
	    {
	      Particle_rep h = S.add_particle(this->m_info_builder(S, chain_id, residue.first, residue.second, "H"));
	      Particle_rep hh1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, residue.second, "1HH3"));
	      Particle_rep hh2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, residue.second, "2HH3"));
	      Particle_rep hh3 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, residue.second, "3HH3"));
	      S.add_bond(n, h);
	      S.add_bond(ch3, hh1);
	      S.add_bond(ch3, hh2);
	      S.add_bond(ch3, hh3);
	    }

	  return n;
	}
      
      Particle_rep c_alpha;
      std::pair<Particle_rep, Particle_rep> p = this->make_backbone(chain_id, residue, S, c_alpha, false, true);
      if(this->m_coarse_level < 2)
	{
	  Particle_rep ot1 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, "C" + residue.second, "O"));
	  Particle_rep ot2 = S.add_particle(this->m_info_builder(S, chain_id, residue.first, "C" + residue.second, "OXT"));
	  S.add_bond(p.second, ot1, CovalentStructure::DOUBLE_BOND);
	  S.add_bond(p.second, ot2);
	  if(this->m_coarse_level < 1)
	    {
	      Particle_rep h = S.add_particle(this->m_info_builder(S, chain_id, residue.first, "C" + residue.second, "H"));
	      S.add_bond(p.first, h);
	    }
	  this->make_sidechain(chain_id, residue, S, c_alpha, "C");   
	}    
      return p.first;
    }
    
    template <class CovalentStructure>
    template <class InputIterator>
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_residues(InputIterator begin, InputIterator end, CovalentStructure& S)const
    {
      InputIterator it = begin;
      InputIterator jt = end; jt--;
      if(it == jt)
	{
	  // std::pair<Particle_rep, Particle_rep> p =
	  this->make_residue(*it, S);
	  return;
	}
      Particle_rep c = this->make_first_residue(*it, S);
      Particle_rep n;
      it++;
      while(it != jt)
	{
	  std::pair<Particle_rep, Particle_rep> p = this->make_residue(*it, S);
	  n = p.first;
	  S.add_bond(c, n);
	  c = p.second;
	  it++;
	}
      n = this->make_last_residue(*it, S);
      S.add_bond(c, n);
    }
    
    template <class CovalentStructure>
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    operator()(const Structure& structure, CovalentStructure& S)const
    {
      
      for(typename Structure::Chains_const_iterator it = structure.chains_begin(); it != structure.chains_end(); it++)
	this->make_residues(it->residues_begin(), it->residues_end(), S);
    }
    
    template <class CovalentStructure>
    template <class Residue>    
    typename T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::Particle_rep
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    add_water(const Residue& residue, CovalentStructure& S)const
    {
      Particle_rep o, h1, h2;
      bool found_h1 = false;
      for(Residue::Atoms_const_iterator it = residue.atoms_begin();  it != residue.atoms_end(); it++)
	{
	  if(it->element().compare("O") == 0)
	    o = S.add_particle(this->m_info_builder(S, *it));

	  if(this->m_coarse_level < 1 && it->element().compare("H") == 0)
	    {
	      if(!found_h1)
		{
		  h1 = S.add_particle(this->m_info_builder(S, *it));
		  S.add_bond(o, h1);
		  found_h1 = true;
		}
	      else
		{
		  h2 = S.add_particle(this->m_info_builder(S, *it));
		  S.add_bond(o, h2);
		}
	    }
	}
      Particle_rep o = S.add_particle(this->m_info_builder(S, chain_id, res_id, "HOH", "O"));
      if(this->m_coarse_level < 1)
	{
	  Particle_rep h1 = S.add_particle(this->m_info_builder(S, chain_id, res_id, "HOH", "H"));
	  Particle_rep h2 = S.add_particle(this->m_info_builder(S, chain_id, res_id, "HOH", "H"));
	  S.add_bond(o, h1);
	  S.add_bond(o, h2);
	}
      return o;
    }
    
  }//end namespace CSB

}//end namespace SBL

#endif
