// Copyright (c) 2008-2018 Inria Sophia Antipolis - Méditerranée (France).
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

#include <iostream>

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

      //! The class itself.
      typedef T_Protein_representation<PolypeptideChain>           Self;

      //! \copydoc SBL::CSB::T_Polypeptide_chain_representation
      typedef PolypeptideChain                                     Polypeptide_chain;

      //! Map from chain identifiers to their representation.
      typedef std::unordered_map<char, Polypeptide_chain>          Polypeptide_chains_map;

      //! Iterator over the map from chain identifiers to their representation.
      typedef typename Polypeptide_chains_map::iterator             Polypeptide_chains_iterator;

      //! Iterator over the map from chain identifiers to their representation (const)x.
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


      /** \fn T_Protein_representation()
	  \brief Builds an empty protein*/
      inline T_Protein_representation();


      //! @}
      //! \name Accessors
      //! @{
      
    public:
      
      //! \fn unsigned get_number_of_particles()const
      //! \brief Return the total number of particles in the protein
      //! \return Total number of particles in the protein.
      inline unsigned get_number_of_particles()const;
      
      //! \fn unsigned get_number_of_embedded_particles()const
      //! \brief Return the number of particles in the protein with an associated geometric model
      //! \return Number of embedded particles in the protein.
      inline unsigned get_number_of_embedded_particles()const;
      
      //! \fn bool is_fully_embedded()const
      //! \brief Return true iff all the chains are fully embedded
      //! \return Return true iff all the chains are fully embedded
      inline bool is_fully_embedded()const;

      //! \fn unsigned get_number_of_bonds()const
      //! \brief Return the total number of bonds in the protein
      //! \return Total number of bonds in the protein.
      inline unsigned get_number_of_bonds()const;

      //! \fn unsigned get_number_of_embedded_bonds()const
      //! \brief Return the number of bonds in the protein where both atoms have an associated geometric model
      //! \return Number of embedded bonds in the protein.
      inline unsigned get_number_of_embedded_bonds()const;

      //! \fn unsigned get_total_number_of_residues() const
      //! \brief Return the total number of residues in the protein
      //! \return Total number of residues in the protein.
      inline unsigned get_total_number_of_residues() const;

      //! \fn unsigned get_number_of_chains()const
      //! \brief Return the number of polypeptide chains
      //! \return Number of polypeptide chains
      inline std::size_t get_number_of_chains()const;

      //! \fn Polypeptide_chain& get_chain(char c)
      //! \brief Return the representation of the chain identified by the input character
      //! \param c Chain identifier
      //! \return Polypeptide chain
      inline Polypeptide_chain& get_chain(char c);

      //! \fn const Polypeptide_chain& get_chain(char c)const
      //! \brief Return a const representation of the chain identified by the input character
      //! \param c Chain identifier
      //! \return Polypeptide chain (const)
      inline const Polypeptide_chain& get_chain(char c)const;

      //! \fn const Polypeptide_chain& get_the_unique_chain()const
      //! \brief Return a const representation of the unique chain of the protein
      //! \return Polypeptide chain
      inline const PolypeptideChain& get_the_unique_chain()const;

      //! \fn Polypeptide_chain& get_the_unique_chain()
      //! \brief Return a const representation of the unique chain of the protein
      //! \return Polypeptide chain
      inline  PolypeptideChain& get_the_unique_chain();
      

      //! \fn std::string& get_name()
      //! \brief Return a reference to the name of this protein
      //! \return Reference to the name.
      inline std::string& get_name();

      //! \fn const std::string& get_name()const
      //! \brief Return the name of this protein
      //! \return Name of this protein.
      inline const std::string& get_name()const;

      //! \fn void statistics(std::ostream& out) const
      //! \brief Return statistics on this protein
      //! \return Statistics on this protein.
      inline void statistics(std::ostream& out) const;

      //! @}
      //! \name Modifiers
      //! @{

    public:

      //! \fn void create_chain(char c, Molecular_model& model, Molecular_covalent_structure& structure, const Conformation_type& C)
      //! \brief Create a polypeptide chain in this protein
      //! \param c Chain identifier
      //! \param model Biophysical model (\ESBTL)
      //! \param structure Covalent structure of this protein
      //! \param C Geometric conformation of this protein
      inline void create_chain(char c, Molecular_model& model, Molecular_covalent_structure& structure, const Conformation_type& C);

      //! @}
      //! \name Traversals
      //! @{
      
    public:

      //! \fn Polypeptide_chains_iterator chains_begin()
      //! \brief Starts the container of chains
      //! \return Iterator at the start of the chain container.
      inline Polypeptide_chains_iterator chains_begin();

      //! \fn Polypeptide_chains_iterator chains_end()
      //! \brief Ends the container of chains
      //! \return Iterator at the end of the chain container.
      inline Polypeptide_chains_iterator chains_end();

      //! \fn Polypeptide_chains_const_iterator chains_begin()const
      //! \brief Starts the container of chains (const)
      //! \return Iterator at the start of the chain container.
      inline Polypeptide_chains_const_iterator chains_begin()const;

      //! \fn Polypeptide_chains_const_iterator chains_end()const
      //! \brief Ends the container of chains (const)
      //! \return Iterator at the end of the chain container.
      inline Polypeptide_chains_const_iterator chains_end()const;

    };//end class T_Protein_representation;

    template <class PolypeptideChain>
    T_Protein_representation<PolypeptideChain>::T_Protein_representation()
      : m_chains()
    {
    }

    template <class PolypeptideChain>
    std::size_t
    T_Protein_representation<PolypeptideChain>::get_number_of_chains()const
    {
      return this->m_chains.size();
    }

    template <class PolypeptideChain>
    unsigned T_Protein_representation<PolypeptideChain>::get_total_number_of_residues()const
    {
      unsigned n = 0;
      for(Polypeptide_chains_const_iterator it = m_chains.begin(); it != m_chains.end(); it++)
        n += it->second.get_number_of_residues();
      return n;
    }

    template <class PolypeptideChain>
    void
    T_Protein_representation<PolypeptideChain>::create_chain(char c, Molecular_model& model, Molecular_covalent_structure& structure, const Conformation_type& C)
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
    PolypeptideChain&
    T_Protein_representation<PolypeptideChain>::get_the_unique_chain()
    {
      assert(this->m_chains.size() == 1);
      return this->m_chains.begin()->second;
    }

    template <class PolypeptideChain>
    const PolypeptideChain&
    T_Protein_representation<PolypeptideChain>::get_the_unique_chain()const
    {
     assert(this->m_chains.size() == 1);
     return this->m_chains.begin()->second;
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
    get_number_of_embedded_particles()const
    {
      unsigned n = 0;
      for(Polypeptide_chains_const_iterator it = chains_begin(); it != chains_end(); it++)
	n += it->second.get_number_of_embedded_particles();
      return n;
    }

    template <class PolypeptideChain>
    bool
    T_Protein_representation<PolypeptideChain>:: 
    is_fully_embedded()const
    {
      for(Polypeptide_chains_const_iterator it = chains_begin(); it != chains_end(); it++)
	      if(!it->second.is_fully_embedded())
	        return false;
      return true;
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
    get_number_of_embedded_bonds()const
    {
      unsigned n = 0;
      for(Polypeptide_chains_const_iterator it = chains_begin(); it != chains_end(); it++)
	      n += it->second.get_number_of_embedded_bonds();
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
    T_Protein_representation<PolypeptideChain>::chains_begin()
    {
      return this->m_chains.begin();
    }

    template <class PolypeptideChain>
    typename T_Protein_representation<PolypeptideChain>::Polypeptide_chains_iterator
    T_Protein_representation<PolypeptideChain>::chains_end()
    {
      return this->m_chains.end();
    }

    template <class PolypeptideChain>
    typename T_Protein_representation<PolypeptideChain>::Polypeptide_chains_const_iterator
    T_Protein_representation<PolypeptideChain>::chains_begin()const
    {
      return this->m_chains.begin();
    }

    template <class PolypeptideChain>
    typename T_Protein_representation<PolypeptideChain>::Polypeptide_chains_const_iterator
    T_Protein_representation<PolypeptideChain>::chains_end()const
    {
      return this->m_chains.end();
    }

    template <typename PolypeptideChain>
    void T_Protein_representation<PolypeptideChain>::statistics(std::ostream& out) const {
      out << "-- -- Number of chains: " << this->get_number_of_chains() << std::endl;
      out << "-- -- Number of residues: " << this->get_total_number_of_residues() << std::endl;
      out << "-- -- Number of particles: " << this->get_number_of_particles() << std::endl;
      out << "-- -- Number of embedded particles: " << this->get_number_of_embedded_particles() << std::endl;
      out << "-- -- Number of bonds: " << this->get_number_of_bonds() << std::endl;
      out << "-- -- Number of embedded bonds: " << this->get_number_of_embedded_bonds() << std::endl;
    }

    
  }//end namespace CSB
}//end namespace SBL

#endif
