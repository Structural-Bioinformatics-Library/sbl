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
      
      typedef typename Particle_info_traits::Aliases                                  Particle_info_aliases;
      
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
      inline Particle_rep make_atom(const Residue& residue, CovalentStructure& S, const std::string& atom_name, int ter = 0)const;

      template <class Residue>
      inline void make_glycine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter = 0)const;
            
      template <class Residue>
      inline void make_alanine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline void make_serine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline void make_threonine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline void make_cysteine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline void make_valine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline void make_leucine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline void make_isoleucine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline void make_methionine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline void make_proline(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline void make_phenylalanine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline void make_tyrosine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline void make_tryptophan(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline void make_aspartic_acid(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline void make_glutamic_acid(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline void make_asparagine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline void make_glutamine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline void make_histidine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline void make_lysine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline void make_arginine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline void make_asx(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline void make_glx(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>
      inline void make_sidechain(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter = 0)const;
      
      template <class Residue>      
      inline std::pair<Particle_rep, Particle_rep> make_backbone(const Residue& residue, CovalentStructure& S, Particle_rep& c_alpha, int ter = 0)const;
            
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
    typename T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::Particle_rep
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_atom(const Residue& residue, CovalentStructure& S, const std::string& atom_name, int ter)const
    {
      for(typename Residue::Atoms_const_iterator it = residue.atoms_begin(); it != residue.atoms_end(); it++)
	{
	  if(Particle_info_aliases()(it->atom_name()).compare(atom_name) == 0)
	    return S.add_particle(this->m_info_builder(S, const_cast<typename Particle_info_traits::Atom_type&>(*it), atom_name, ter));
	}
      std::string res_name = residue.residue_name();
      return S.add_particle(this->m_info_builder(S, residue.chain().chain_identifier(), residue.residue_sequence_number(), res_name, atom_name, ter));
    }
    
    template <class CovalentStructure>
    template <class Residue>
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_glycine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter)const
    {
      if(this->m_coarse_level > 0)
	return;
      
      Particle_rep ha1 = this->make_atom(residue, S, "HA1", ter);
      Particle_rep ha2 = this->make_atom(residue, S, "HA2", ter);
      S.add_bond(c_alpha, ha1);
      S.add_bond(c_alpha, ha2);
    }
      
    template <class CovalentStructure>
    template <class Residue>    
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_alanine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter)const
    {
      if(this->m_coarse_level == 3)
	return;
      
      Particle_rep c_beta = this->make_atom(residue, S, "CB", ter);
      S.add_bond(c_alpha, c_beta);
      
      if(this->m_coarse_level > 0)
	return;
      
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB1", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hb3 = this->make_atom(residue, S, "HB3", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(c_beta, hb3);
    }
      
    template <class CovalentStructure>
    template <class Residue>    
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_serine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter)const
    {
      if(this->m_coarse_level == 3)
	{
	  Particle_rep p1 = this->make_atom(residue, S, "P1-SER-1");
	  S.add_bond(c_alpha, p1);
	  return;
	}
      
      Particle_rep c_beta = this->make_atom(residue, S, "CB", ter);
      Particle_rep o_gamma = this->make_atom(residue, S, "OG", ter);
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, o_gamma);
      
      if(this->m_coarse_level > 0)
	return;
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB1", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hg = this->make_atom(residue, S, "HG", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(o_gamma, hg);
    }
      
    template <class CovalentStructure>
    template <class Residue>    
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_threonine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter)const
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
    }
      
    template <class CovalentStructure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_cysteine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter)const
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
      Particle_rep hb1 = this->make_atom(residue, S, "HB1", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hg = this->make_atom(residue, S, "HG", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(s_gamma, hg);
    }
      
    template <class CovalentStructure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_valine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter)const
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
    }
      
    template <class CovalentStructure>
    template <class Residue>    
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_leucine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter)const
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
      Particle_rep hb1 = this->make_atom(residue, S, "HB1", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB2", ter);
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
    }
      
    template <class CovalentStructure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_isoleucine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter)const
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
      Particle_rep hg11 = this->make_atom(residue, S, "HG11", ter);
      Particle_rep hg12 = this->make_atom(residue, S, "HG12", ter);
      Particle_rep hd1 = this->make_atom(residue, S, "HD1", ter);
      Particle_rep hd2 = this->make_atom(residue, S, "HD2", ter);
      Particle_rep hd3 = this->make_atom(residue, S, "HD3", ter);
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
    make_methionine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter)const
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
      Particle_rep hb1 = this->make_atom(residue, S, "HB1", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hg1 = this->make_atom(residue, S, "HG1", ter);
      Particle_rep hg2 = this->make_atom(residue, S, "HG2", ter);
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
    }
      
    template <class CovalentStructure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_proline(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter)const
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
      Particle_rep hb = this->make_atom(residue, S, "HB", ter);
      Particle_rep hg1 = this->make_atom(residue, S, "HG1", ter);
      Particle_rep hg2 = this->make_atom(residue, S, "HG2", ter);
      Particle_rep hd1 = this->make_atom(residue, S, "HD1", ter);
      Particle_rep hd2 = this->make_atom(residue, S, "HD2", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb);
      S.add_bond(c_gamma, hg1);
      S.add_bond(c_gamma, hg2);
      S.add_bond(c_delta, hd1);
      S.add_bond(c_delta, hd2);
    }
      
    template <class CovalentStructure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_phenylalanine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter)const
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
      S.add_bond(c_gamma, c_delta_1, CovalentStructure::DOUBLE_BOND);
      S.add_bond(c_gamma, c_delta_2);
      S.add_bond(c_delta_1, c_epsilon_1);
      S.add_bond(c_delta_2, c_epsilon_2, CovalentStructure::DOUBLE_BOND);
      S.add_bond(c_epsilon_1, c_zeta, CovalentStructure::DOUBLE_BOND);
      S.add_bond(c_epsilon_2, c_zeta);
      
      if(this->m_coarse_level > 0)
	return;
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB1", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB2", ter);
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
    }
      
    template <class CovalentStructure>   
    template <class Residue>     
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_tyrosine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter)const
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
      S.add_bond(c_gamma, c_delta_1, CovalentStructure::DOUBLE_BOND);
      S.add_bond(c_gamma, c_delta_2);
      S.add_bond(c_delta_1, c_epsilon_1);
      S.add_bond(c_delta_2, c_epsilon_2, CovalentStructure::DOUBLE_BOND);
      S.add_bond(c_epsilon_1, c_zeta, CovalentStructure::DOUBLE_BOND);
      S.add_bond(c_epsilon_2, c_zeta);
      S.add_bond(c_zeta, o_heta);
      
      if(this->m_coarse_level > 0)
	return;
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB1", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB2", ter);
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
    }
      
    template <class CovalentStructure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_tryptophan(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter)const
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
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB1", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep he1 = this->make_atom(residue, S, "HE1", ter); 
      Particle_rep hd2 = this->make_atom(residue, S, "HD2", ter);
      Particle_rep he2 = this->make_atom(residue, S, "HE2", ter);
      Particle_rep he3 = this->make_atom(residue, S, "HE3", ter);    
      Particle_rep hz2 = this->make_atom(residue, S, "HZ2", ter);  
      Particle_rep hh2 = this->make_atom(residue, S, "HH2", ter);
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
    make_aspartic_acid(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter)const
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
      S.add_bond(c_gamma, o_delta_1, CovalentStructure::DOUBLE_BOND);
      S.add_bond(c_gamma, o_delta_2);
      
      if(this->m_coarse_level > 0)
	return;
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB1", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hd2 = this->make_atom(residue, S, "HD2", ter);
      S.add_bond(c_alpha, ha);
      S.add_bond(c_beta, hb1);
      S.add_bond(c_beta, hb2);
      S.add_bond(o_delta_2, hd2);
    }
      
    template <class CovalentStructure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_glutamic_acid(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter)const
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
      S.add_bond(c_delta, o_epsilon_1, CovalentStructure::DOUBLE_BOND);
      S.add_bond(c_delta, o_epsilon_2);
      
      if(this->m_coarse_level > 0)
	return;
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB1", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hg1 = this->make_atom(residue, S, "HG1", ter);
      Particle_rep hg2 = this->make_atom(residue, S, "HG2", ter);
      Particle_rep he2 = this->make_atom(residue, S, "HE2", ter);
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
    make_asparagine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter)const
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
      S.add_bond(c_gamma, o_delta_1, CovalentStructure::DOUBLE_BOND);
      S.add_bond(c_gamma, n_delta_2);
      
      if(this->m_coarse_level > 0)
	return;
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB1", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hd21 = this->make_atom(residue, S, "HD21", ter);
      Particle_rep hd22 = this->make_atom(residue, S, "HD22", ter);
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
    make_glutamine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter)const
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
      S.add_bond(c_delta, o_epsilon_1, CovalentStructure::DOUBLE_BOND);
      S.add_bond(c_delta, n_epsilon_2);
      
      if(this->m_coarse_level > 0)
	return;
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB1", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hg1 = this->make_atom(residue, S, "HG1", ter);
      Particle_rep hg2 = this->make_atom(residue, S, "HG2", ter);
      Particle_rep he21 = this->make_atom(residue, S, "HE21", ter);
      Particle_rep he22 = this->make_atom(residue, S, "HE22", ter);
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
    make_histidine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter)const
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
      S.add_bond(c_alpha, c_beta);
      S.add_bond(c_beta, c_gamma);
      S.add_bond(c_gamma, n_delta_1);
      S.add_bond(c_gamma, c_delta_2, CovalentStructure::DOUBLE_BOND);
      S.add_bond(n_delta_1, c_epsilon_1);
      S.add_bond(c_delta_2, n_epsilon_2, CovalentStructure::DOUBLE_BOND);
      
      if(this->m_coarse_level > 0)
	return;
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB1", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hd1 = this->make_atom(residue, S, "HD1", ter);
      Particle_rep hd2 = this->make_atom(residue, S, "HD2", ter);
      Particle_rep he1 = this->make_atom(residue, S, "HE1", ter);
      Particle_rep he2 = this->make_atom(residue, S, "HE2", ter);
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
    make_lysine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter)const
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
      Particle_rep hb1 = this->make_atom(residue, S, "HB1", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hg1 = this->make_atom(residue, S, "HG1", ter);
      Particle_rep hg2 = this->make_atom(residue, S, "HG2", ter);
      Particle_rep hd1 = this->make_atom(residue, S, "HD1", ter);
      Particle_rep hd2 = this->make_atom(residue, S, "HD2", ter);
      Particle_rep he1 = this->make_atom(residue, S, "HE1", ter);
      Particle_rep he2 = this->make_atom(residue, S, "HE2", ter);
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
    }
      
    template <class CovalentStructure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_arginine(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter)const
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
      S.add_bond(c_zeta, n_heta_2, CovalentStructure::DOUBLE_BOND);
      
      if(this->m_coarse_level > 0)
	return;
      Particle_rep ha = this->make_atom(residue, S, "HA", ter);
      Particle_rep hb1 = this->make_atom(residue, S, "HB1", ter);
      Particle_rep hb2 = this->make_atom(residue, S, "HB2", ter);
      Particle_rep hg1 = this->make_atom(residue, S, "HG1", ter);
      Particle_rep hg2 = this->make_atom(residue, S, "HG2", ter);
      Particle_rep hd1 = this->make_atom(residue, S, "HD1", ter);
      Particle_rep hd2 = this->make_atom(residue, S, "HD2", ter);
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
    }
      
    template <class CovalentStructure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_asx(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter)const
    {
    }
      
    template <class CovalentStructure>
    template <class Residue>        
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_glx(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter)const
    {
    }
    
    template <class CovalentStructure>
    template <class Residue>    
    void
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_sidechain(const Residue& residue, CovalentStructure& S, Particle_rep c_alpha, int ter)const
    {
      if(residue.residue_name().compare("GLY") == 0 || residue.residue_name().compare("G") == 0)
	this->make_glycine(residue, S, c_alpha, ter);
      else if(residue.residue_name().compare("ALA") == 0 || residue.residue_name().compare("A") == 0)      
	this->make_alanine(residue, S, c_alpha, ter);
      else if(residue.residue_name().compare("SER") == 0 || residue.residue_name().compare("S") == 0)        
	this->make_serine(residue, S, c_alpha, ter);
      else if(residue.residue_name().compare("THR") == 0 || residue.residue_name().compare("T") == 0)        
	this->make_threonine(residue, S, c_alpha, ter);
      else if(residue.residue_name().compare("CYS") == 0 || residue.residue_name().compare("C") == 0)        
	this->make_cysteine(residue, S, c_alpha, ter);
      else if(residue.residue_name().compare("VAL") == 0 || residue.residue_name().compare("V") == 0)        
	this->make_valine(residue, S, c_alpha, ter);
      else if(residue.residue_name().compare("LEU") == 0 || residue.residue_name().compare("L") == 0)        
	this->make_leucine(residue, S, c_alpha, ter);
      else if(residue.residue_name().compare("ILE") == 0 || residue.residue_name().compare("I") == 0)        
	this->make_isoleucine(residue, S, c_alpha, ter);
      else if(residue.residue_name().compare("MET") == 0 || residue.residue_name().compare("M") == 0)        
	this->make_methionine(residue, S, c_alpha, ter);
      else if(residue.residue_name().compare("PRO") == 0 || residue.residue_name().compare("P") == 0)        
	this->make_proline(residue, S, c_alpha, ter);
      else if(residue.residue_name().compare("PHE") == 0 || residue.residue_name().compare("F") == 0)        
	this->make_phenylalanine(residue, S, c_alpha, ter);
      else if(residue.residue_name().compare("TYR") == 0 || residue.residue_name().compare("Y") == 0)        
	this->make_tyrosine(residue, S, c_alpha, ter);
      else if(residue.residue_name().compare("TRP") == 0 || residue.residue_name().compare("W") == 0)        
	this->make_tryptophan(residue, S, c_alpha, ter);
      else if(residue.residue_name().compare("ASP") == 0 || residue.residue_name().compare("D") == 0)        
	this->make_aspartic_acid(residue, S, c_alpha, ter);
      else if(residue.residue_name().compare("GLU") == 0 || residue.residue_name().compare("E") == 0)        
	this->make_glutamic_acid(residue, S, c_alpha, ter);
      else if(residue.residue_name().compare("ASN") == 0 || residue.residue_name().compare("N") == 0)        
	this->make_asparagine(residue, S, c_alpha, ter);
      else if(residue.residue_name().compare("GLN") == 0 || residue.residue_name().compare("Q") == 0)        
	this->make_glutamine(residue, S, c_alpha, ter);
      else if(residue.residue_name().compare("HIS") == 0 || residue.residue_name().compare("H") == 0)        
	this->make_histidine(residue, S, c_alpha, ter);
      else if(residue.residue_name().compare("LYS") == 0 || residue.residue_name().compare("K") == 0)        
	this->make_lysine(residue, S, c_alpha, ter);
      else if(residue.residue_name().compare("ARG") == 0 || residue.residue_name().compare("R") == 0)
	this->make_arginine(residue, S, c_alpha, ter);
      // //Case of coarse graining level 2 only
      // else if(residue.residue_name().compare("ASX") == 0 || residue.residue_name().compare("B") == 0)
      // 	this->make_asx(residue, S, c_alpha, ter);
      // else if(residue.residue_name().compare("GLX") == 0 || residue.residue_name().compare("Z") == 0)
      // 	this->make_glx(residue, S, c_alpha, ter);	
    }
    
    template <class CovalentStructure>
    template <class Residue>    
    std::pair<typename T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::Particle_rep,
	      typename T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::Particle_rep>
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_backbone(const Residue& residue, CovalentStructure& S, Particle_rep& c_alpha, int ter)const
    {
      if(this->m_coarse_level > 1)
	{
	  c_alpha = this->make_atom(residue, S, "CA");
	  return std::make_pair(c_alpha, c_alpha);
	}

      std::string resname = residue.residue_name();
      Particle_rep nitrogen = this->make_atom(residue, S, "N", ter);
      c_alpha = this->make_atom(residue, S, "CA", ter);
      Particle_rep carbon = this->make_atom(residue, S, "C", ter);
      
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
      if(residue.residue_name().compare("ALA") == 0 || residue.residue_name().compare("A") == 0)
	atom_name = "P4-ALA-0";
      else
	atom_name = "P5-" + residue.residue_name() + "-0";
      Particle_rep bb = this->make_atom(residue, S, atom_name);

      this->make_sidechain(residue, S, bb);
      return std::make_pair(bb, bb);
    }
        
    template <class CovalentStructure>
    template <class Residue>    
    typename T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::Particle_rep
    T_Molecular_covalent_structure_builder_for_proteins<CovalentStructure>::
    make_first_residue(const Residue& residue, CovalentStructure& S)const
    {
      if(this->m_coarse_level == 3)
	return this->make_martini(residue, S).first;

      //Special case when the first residue is ACE in atomic representation (with or without hydrogens)
      if(this->m_coarse_level < 2 && residue.residue_name().compare("ACE") == 0)
	{
	  Particle_rep ch3 = this->make_atom(residue, S, "CH3");
	  Particle_rep c = this->make_atom(residue, S, "C");
	  Particle_rep o = this->make_atom(residue, S, "O");
	  S.add_bond(ch3, c);
	  S.add_bond(c, o, CovalentStructure::DOUBLE_BOND);

	  if(this->m_coarse_level == 0)
	    {
	      Particle_rep hh1 = this->make_atom(residue, S, "HH31");
	      Particle_rep hh2 = this->make_atom(residue, S, "HH32");
	      Particle_rep hh3 = this->make_atom(residue, S, "HH33");
	      S.add_bond(ch3, hh1);
	      S.add_bond(ch3, hh2);
	      S.add_bond(ch3, hh3);
	    }

	  return c;
	}
      
      Particle_rep c_alpha;
      std::pair<Particle_rep, Particle_rep> p = this->make_backbone(residue, S, c_alpha, 1);
      Particle_rep oxygen = this->make_atom(residue, S, "O", 1);
      S.add_bond(p.second, oxygen, CovalentStructure::DOUBLE_BOND);
      if(this->m_coarse_level < 1)
	{
	  if(residue.residue_name().compare("PRO") != 0)
	    {
	      Particle_rep h1 = this->make_atom(residue, S, "H1", 1);
	      S.add_bond(p.first, h1);
	    }
	  Particle_rep h2 = this->make_atom(residue, S, "H2", 1);
	  Particle_rep h3 = this->make_atom(residue, S, "H3", 1);
	  S.add_bond(p.first, h2);
	  S.add_bond(p.first, h3);
	}
      
      if(this->m_coarse_level < 2)
	{
	  this->make_sidechain(residue, S, c_alpha, 1);
	  if(residue.residue_name().compare("PRO") == 0)
	    {
	      std::pair<bool, Particle_rep> cd = typename Particle_info_traits::Finder()(S, residue.chain().chain_identifier(), residue.residue_sequence_number(), "CD");
	      S.add_bond(p.first, cd.second);
	    }
	}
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
	return this->make_martini(residue, S);
      
      Particle_rep c_alpha;
      std::pair<Particle_rep, Particle_rep> p = this->make_backbone(residue, S, c_alpha);
      Particle_rep oxygen = this->make_atom(residue, S, "O");
      S.add_bond(p.second, oxygen, CovalentStructure::DOUBLE_BOND);
            
      if(this->m_coarse_level < 1)
	if(residue.residue_name().compare("PRO") != 0)
	  {
	    Particle_rep h = this->make_atom(residue, S, "H");
	    S.add_bond(p.first, h);
	  }
      if(this->m_coarse_level < 2)
	{
	  this->make_sidechain(residue, S, c_alpha);
	  if(residue.residue_name().compare("PRO") == 0)
	    {
	      std::pair<bool, Particle_rep> cd = typename Particle_info_traits::Finder()(S, residue.chain().chain_identifier(), residue.residue_sequence_number(), "CD");
	      S.add_bond(p.first, cd.second);
	    }	  
	}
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
	  Particle_rep n = this->make_atom(residue, S, "N");
	  Particle_rep ch3 = this->make_atom(residue, S, "CH3");
	  S.add_bond(n, ch3);

	  if(this->m_coarse_level == 0)
	    {
	      Particle_rep h = this->make_atom(residue, S, "H");
	      Particle_rep hh1 = this->make_atom(residue, S, "HH31");
	      Particle_rep hh2 = this->make_atom(residue, S, "HH32");
	      Particle_rep hh3 = this->make_atom(residue, S, "HH33");
	      S.add_bond(n, h);
	      S.add_bond(ch3, hh1);
	      S.add_bond(ch3, hh2);
	      S.add_bond(ch3, hh3);
	    }
	  return n;
	}
      
      Particle_rep c_alpha;
      std::pair<Particle_rep, Particle_rep> p = this->make_backbone(residue, S, c_alpha, -1);
      if(this->m_coarse_level < 2)
	{
	  Particle_rep ot1 = this->make_atom(residue, S, "O", -1);
	  Particle_rep ot2 = this->make_atom(residue, S, "OXT", -1);
	  S.add_bond(p.second, ot1, CovalentStructure::DOUBLE_BOND);
	  S.add_bond(p.second, ot2);
	  if(this->m_coarse_level < 1)
	    if(residue.residue_name().compare("PRO") != 0)
	      {
		Particle_rep h = this->make_atom(residue, S, "H", -1);
		S.add_bond(p.first, h);
	      }
	  this->make_sidechain(residue, S, c_alpha, -1);  
	  if(residue.residue_name().compare("PRO") == 0)
	    {
	      std::pair<bool, Particle_rep> cd = typename Particle_info_traits::Finder()(S, residue.chain().chain_identifier(), residue.residue_sequence_number(), "CD");
	      S.add_bond(p.first, cd.second);
	    } 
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
      std::size_t nb = std::distance(begin, end);
      InputIterator jt = it; std::advance(jt, nb-1);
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
    template <class Structure>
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
      Particle_rep o = this->make_atom(residue, S, "O");
      if(this->m_coarse_level < 1)
	{
	  Particle_rep h1 = this->make_atom(residue, S, "H");
	  Particle_rep h2 = this->make_atom(residue, S, "H");
	  S.add_bond(o, h1);
	  S.add_bond(o, h2);
	}
      return o;
    }
    
  }//end namespace CSB

}//end namespace SBL

#endif
