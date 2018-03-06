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
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Romain Tetley <romain.tetley@inria.fr>
//                
//                

#ifndef _SBL_CSB_PROTEIN_REPRESENTATION_HPP_
#define _SBL_CSB_PROTEIN_REPRESENTATION_HPP_

#ifndef _ESBTL_DEFAULT_H_
#define _ESBTL_DEFAULT_H_
#include <ESBTL/default.h>
#endif

#ifndef _ESBTL_CGAL_EPIC_KERNEL_WITH_ATOM_H_
#define _ESBTL_CGAL_EPIC_KERNEL_WITH_ATOM_H_
#include <ESBTL/CGAL/EPIC_kernel_with_atom.h>
#endif

#ifndef _SBL_CSB_POLYPEPTIDE_CHAIN_REPRESENTATION_HPP_
#include <SBL/CSB/Polypeptide_chain_representation.hpp>
#endif

#ifndef _SBL_IO_PROTEIN_REPRESENTATION_LOADER_HPP_
#include <SBL/IO/Protein_representation_loader.hpp>
#endif

/** \file Protein_representation.hpp
    \brief A container of Polypeptide chains loaded from a PDB file, see SBL::CSB::T_Polypeptide_chain_representation .
    \author Frederic Cazals and Romain Tetley
    \details 
    <b>Namespace</b>: None\n

    <b>Dependency level</b>: 0\n
    
    <b>Dependency list</b>: None\n
    
    <b>External Dependency list</b> :
    
    \li ESBTL
*/
namespace SBL
{
  namespace CSB
  {
    //List of classes
    template <class PolypeptideChain>
    class T_Protein_representation;
    
    /**
       \sbl_add_package_main_class{Protein_representation, T_Protein_representation,
       Representaiton of a protein with its polypeptide chains.,
       \details Representaiton of a protein with its polypeptide chains.
       \tparam PolypeptideChain Representation of a polypeptide chain (see SBL::CSB::T_Polypeptide_chain_representation)
              
       }
    */
    
    template <class PolypeptideChain>
    class T_Protein_representation
    {

      //Types

    public:

      typedef T_Protein_representation<PolypeptideChain>           Self;

      typedef PolypeptideChain                                     Polypeptide_chain;

      typedef std::unordered_map<char, Polypeptide_chain>          Polypeptide_chains_map;

      typedef typename Polypeptide_chains_map::iterator             Polypeptide_chains_iterator;

      typedef typename Polypeptide_chains_map::const_iterator       Polypeptide_chains_const_iterator;

    private:

      typedef typename Polypeptide_chain::Molecular_model           Molecular_model;
      
      typedef typename Polypeptide_chain::Molecular_covalent_structure           Molecular_covalent_structure;
      
      typedef typename Polypeptide_chain::Conformation_type                      Conformation_type;

      //! \name Attributes
      //! @{

    private:

      Polypeptide_chains_map m_chains;

      std::string m_name;

      //! @}
      //! \name Constructors
      //! @{
      
    public:

      inline T_Protein_representation(void);


      //! @}
      //! \name Accessors
      //! @{
      
    public:
      
      inline unsigned get_number_of_particles()const;
      
      inline unsigned get_number_of_modeled_particles()const;

      inline unsigned get_number_of_bonds()const;

      inline unsigned get_number_of_modeled_bonds()const;

      inline std::size_t get_number_of_chains(void)const;

      inline Polypeptide_chain& get_chain(char c);

      inline const Polypeptide_chain& get_chain(char c)const;

      inline std::string& get_name(void);

      inline const std::string& get_name(void)const;

      //! @}
      //! \name Modifiers
      //! @{

    public:

      inline Polypeptide_chain& create_chain(char c, const Molecular_model& model, const Molecular_covalent_structure& structure, const Conformation_type& C);

      //! @}
      //! \name Traversals
      //! @{
      
    public:

      inline Polypeptide_chains_iterator chains_begin(void);

      inline Polypeptide_chains_iterator chains_end(void);

      inline Polypeptide_chains_const_iterator chains_begin(void)const;

      inline Polypeptide_chains_const_iterator chains_end(void)const;

    };//end class T_Protein_representation;

    template <class PolypeptideChain>
    T_Protein_representation<PolypeptideChain>::T_Protein_representation(void) : m_chains()
    {
    }

    template <class PolypeptideChain>
    std::size_t
    T_Protein_representation<PolypeptideChain>::get_number_of_chains(void)const
    {
      return this->m_chains.size();
    }

    template <class PolypeptideChain>
    PolypeptideChain&
    T_Protein_representation<PolypeptideChain>::create_chain(char c, const Molecular_model& model, const Molecular_covalent_structure& structure, const Conformation_type& C)
    {
      assert(this->m_chains.find(c) == this->m_chains.end());
      this->m_chains.insert(std::make_pair(c, Polypeptide_chain(model, structure, C)));
    }

    template <class PolypeptideChain>
    PolypeptideChain&
    T_Protein_representation<PolypeptideChain>::get_chain(char c)
    {
      assert(this->m_chains.find(c) != this->m_chains.end());
      return this->m_chains.find(c)->second;
    }

    template <class PolypeptideChain>
    const PolypeptideChain&
    T_Protein_representation<PolypeptideChain>::get_chain(char c)const
    {
      assert(this->m_chains.find(c) != this->m_chains.end());
      return this->m_chains.find(c)->second;
    }

    template <class PolypeptideChain>
    std::string&
    T_Protein_representation<PolypeptideChain>::get_name()
    {
      return this->m_name;
    }

    template <class PolypeptideChain>
    const std::string&
    T_Protein_representation<PolypeptideChain>::get_name()const
    {
      return this->m_name;
    }

    template <class PolypeptideChain>
    unsigned
    T_Protein_representation<PolypeptideChain>:: 
    get_number_of_modeled_particles()const
    {
      unsigned n = 0;
      for(Polypeptide_chains_const_iterator it = chains_begin(); it != chains_end(); it++)
	n += it->second.get_number_of_modeled_particles();
      return n;
    }


    template <class PolypeptideChain>
    unsigned
    T_Protein_representation<PolypeptideChain>:: 
    get_number_of_particles()const
    {
      unsigned n = 0;
      for(Polypeptide_chains_const_iterator it = chains_begin(); it != chains_end(); it++)
	n += it->second.get_number_of_particles();
      return n;
    }

    template <class PolypeptideChain>
    unsigned
    T_Protein_representation<PolypeptideChain>:: 
    get_number_of_modeled_bonds()const
    {
      unsigned n = 0;
      for(Polypeptide_chains_const_iterator it = chains_begin(); it != chains_end(); it++)
	n += it->second.get_number_of_modeled_bonds();
      return n;
    }


    template <class PolypeptideChain>
    unsigned
    T_Protein_representation<PolypeptideChain>:: 
    get_number_of_bonds()const
    {
      unsigned n = 0;
      for(Polypeptide_chains_const_iterator it = chains_begin(); it != chains_end(); it++)
	n += it->second.get_number_of_bonds();
      return n;
    }

    template <class PolypeptideChain>
    typename T_Protein_representation<PolypeptideChain>::Polypeptide_chains_iterator
    T_Protein_representation<PolypeptideChain>::chains_begin(void)
    {
      return this->m_chains.begin();
    }

    template <class PolypeptideChain>
    typename T_Protein_representation<PolypeptideChain>::Polypeptide_chains_iterator
    T_Protein_representation<PolypeptideChain>::chains_end(void)
    {
      return this->m_chains.end();
    }

    template <class PolypeptideChain>
    typename T_Protein_representation<PolypeptideChain>::Polypeptide_chains_const_iterator
    T_Protein_representation<PolypeptideChain>::chains_begin(void)const
    {
      return this->m_chains.begin();
    }

    template <class PolypeptideChain>
    typename T_Protein_representation<PolypeptideChain>::Polypeptide_chains_const_iterator
    T_Protein_representation<PolypeptideChain>::chains_end(void)const
    {
      return this->m_chains.end();
    }
    
  }//end namespace CSB
}//end namespace SBL

#endif
