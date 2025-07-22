#pragma once

#include <iostream>

#include <SBL/CSB/Polynucleotide_chain_representation.hpp>

/** \file Nucleic_acid_representation.hpp
    \brief A container of Polynucleotide chains loaded from a PDB file, see SBL::CSB::T_Polynucleotide_chain_representation .
    \author Frederic Cazals and Charles Robert via FC and Romain Tetley
    \details 
    <b>Namespace</b>: None\n

    <b>Dependency level</b>: 0\n
    
    <b>Dependency list</b>: None\n
    
    <b>External Dependency list</b> :
    
*/
namespace SBL {
  namespace CSB {
    //List of classes
    template <class PolynucleotideChain>
    class T_Nucleic_acid_representation;
    
    /**
       \sbl_add_package_main_class{Nucleic_acid_representation, T_Nucleic_acid_representation,
       Representaiton of a nucleic acid with its polynucleotide chains.,
       \details Representaiton of a nucleic acid with its polynucleotide chains.
       \tparam PolynucleotideChain Representation of a polynucleotide chain (see SBL::CSB::T_Polynucleotide_chain_representation)
              
       }
    */
    
    template <class PolynucleotideChain>
    class T_Nucleic_acid_representation
    {

      //Types

    public:

      //! The class itself.
      typedef T_Nucleic_acid_representation<PolynucleotideChain>           Self;
      //! \copydoc SBL::CSB::T_Polynucleotide_chain_representation
      typedef PolynucleotideChain                                     Polynucleotide_chain;

      //! Map from chain identifiers to their representation.
      typedef std::unordered_map<char, Polynucleotide_chain>          Polynucleotide_chains_map;

      //! Iterator over the map from chain identifiers to their representation.
      typedef typename Polynucleotide_chains_map::iterator             Polynucleotide_chains_iterator;

      //! Iterator over the map from chain identifiers to their representation (const)x.
      typedef typename Polynucleotide_chains_map::const_iterator       Polynucleotide_chains_const_iterator;


    // private:

	  typedef typename Polynucleotide_chain::Particle_traits                Particle_traits;
      typedef typename  Particle_traits::Molecular_system                   Molecular_system;
      typedef typename Polynucleotide_chain::Molecular_model::Chain         Chain;
      typedef typename Polynucleotide_chain::Molecular_covalent_structure   Molecular_covalent_structure;
      typedef typename Polynucleotide_chain::Conformation_type              Conformation_type;

      //! \name Attributes
      //! @{

    private:

      Polynucleotide_chains_map m_chains;

      std::string m_name;

      //! @}
      //! \name Constructors
      //! @{
      
    public:


      /** \fn T_Nucleic_acid_representation()
	  \brief Builds an empty nucleic acid*/
      inline T_Nucleic_acid_representation();


      //! @}
      //! \name Accessors
      //! @{
      
    public:
      
      //! \fn unsigned get_number_of_particles()const
      //! \brief Return the total number of particles in the nucleic acid
      //! \return Total number of particles in the nucleic acid.
      inline unsigned get_number_of_particles()const;
      
      //! \fn unsigned get_number_of_embedded_particles()const
      //! \brief Return the number of particles in the nucleic acid with an associated geometric model
      //! \return Number of embedded particles in the nucleic acid.
      inline unsigned get_number_of_embedded_particles()const;
      
      //! \fn bool is_fully_embedded()const
      //! \brief Return true iff all the chains are fully embedded
      //! \return Return true iff all the chains are fully embedded
      inline bool is_fully_embedded()const;

      //! \fn unsigned get_number_of_bonds()const
      //! \brief Return the total number of bonds in the nucleic acid
      //! \return Total number of bonds in the nucleic acid.
      inline unsigned get_number_of_bonds()const;

      //! \fn unsigned get_number_of_embedded_bonds()const
      //! \brief Return the number of bonds in the nucleic acid where both atoms have an associated geometric model
      //! \return Number of embedded bonds in the nucleic acid.
      inline unsigned get_number_of_embedded_bonds()const;

      //! \fn unsigned get_total_number_of_residues() const
      //! \brief Return the total number of residues in the nucleic acid
      //! \return Total number of residues in the nucleic acid.
      inline unsigned get_total_number_of_residues() const;

      //! \fn unsigned get_number_of_chains()const
      //! \brief Return the number of polynucleotide chains
      //! \return Number of polynucleotide chains
      inline std::size_t get_number_of_chains()const;

      //! \fn Polynucleotide_chain& get_chain(char c)
      //! \brief Return the representation of the chain identified by the input character
      //! \param c Chain identifier
      //! \return Polynucleotide chain
      inline Polynucleotide_chain& get_chain(char c);

      //! \fn const Polynucleotide_chain& get_chain(char c)const
      //! \brief Return a const representation of the chain identified by the input character
      //! \param c Chain identifier
      //! \return Polynucleotide chain (const)
      inline const Polynucleotide_chain& get_chain(char c)const;

      //! \fn const Polynucleotide_chain& get_the_unique_chain()const
      //! \brief Return a const representation of the unique chain of the nucleic acid
      //! \return Polynucleotide chain
      inline const PolynucleotideChain& get_the_unique_chain()const;

      //! \fn Polynucleotide_chain& get_the_unique_chain()
      //! \brief Return a const representation of the unique chain of the nucleic acid
      //! \return Polynucleotide chain
      inline  PolynucleotideChain& get_the_unique_chain();
      

      //! \fn std::string& get_name()
      //! \brief Return a reference to the name of this nucleic acid
      //! \return Reference to the name.
      inline std::string& get_name();

      //! \fn const std::string& get_name()const
      //! \brief Return the name of this nucleic acid
      //! \return Name of this nucleic acid.
      inline const std::string& get_name()const;

      //! \fn void statistics(std::ostream& out) const
      //! \brief Return statistics on this nucleic acid
      //! \return Statistics on this nucleic acid.
      inline void statistics(std::ostream& out) const;

      //! @}
      //! \name Modifiers
      //! @{

    public:

      //! \fn void create_chain(char c, Chain& chain, Molecular_covalent_structure& structure, const Conformation_type& C)
      //! \brief Create a polynucleotide chain in this nucleic acid
      //! \param c Chain identifier
      //! \param chain from a Biophysical model
      //! \param structure Covalent structure of this nucleic acid
      //! \param C Geometric conformation of this nucleic acid
      inline void create_chain(char c, Chain& chain, Molecular_covalent_structure& structure, const Conformation_type& C);

      //! @}
      //! \name Traversals
      //! @{
      
    public:

      //! \fn unsigned get_polynucleotide_chain_representation()const
      //! \brief Returns the polynucleotide chain representations
      //! \return Returns the polynucleotide chain representations
      const Polynucleotide_chains_map& get_polynucleotide_chain_representations() const;

      //! \fn Polynucleotide_chains_iterator chains_begin()
      //! \brief Starts the container of chains
      //! \return Iterator at the start of the chain container.
      inline Polynucleotide_chains_iterator chains_begin();

      //! \fn Polynucleotide_chains_iterator chains_end()
      //! \brief Ends the container of chains
      //! \return Iterator at the end of the chain container.
      inline Polynucleotide_chains_iterator chains_end();

      //! \fn Polynucleotide_chains_const_iterator chains_begin()const
      //! \brief Starts the container of chains (const)
      //! \return Iterator at the start of the chain container.
      inline Polynucleotide_chains_const_iterator chains_begin()const;

      //! \fn Polynucleotide_chains_const_iterator chains_end()const
      //! \brief Ends the container of chains (const)
      //! \return Iterator at the end of the chain container.
      inline Polynucleotide_chains_const_iterator chains_end()const;

    };//end class T_Nucleic_acid_representation;

    template <class PolynucleotideChain>
    T_Nucleic_acid_representation<PolynucleotideChain>::T_Nucleic_acid_representation()
      : m_chains()
    {
    }

    template <class PolynucleotideChain>
    const typename T_Nucleic_acid_representation<PolynucleotideChain>::Polynucleotide_chains_map&
    T_Nucleic_acid_representation<PolynucleotideChain>::
    get_polynucleotide_chain_representations() const {
        return m_chains;
      }

    template <class PolynucleotideChain>
    std::size_t
    T_Nucleic_acid_representation<PolynucleotideChain>::get_number_of_chains()const
    {
      return this->m_chains.size();
    }

    template <class PolynucleotideChain>
    unsigned T_Nucleic_acid_representation<PolynucleotideChain>::get_total_number_of_residues()const
    {
      unsigned n = 0;
      for(Polynucleotide_chains_const_iterator it = m_chains.begin(); it != m_chains.end(); it++)
        n += it->second.get_number_of_residues();
      return n;
    }

    template <class PolynucleotideChain>
    void
    T_Nucleic_acid_representation<PolynucleotideChain>::create_chain(char c, Chain& chain, Molecular_covalent_structure& structure, const Conformation_type& C)
    {
      // Ensures the chain is not already present
      assert(this->m_chains.find(c) == this->m_chains.end());
      this->m_chains.insert(std::make_pair(c, Polynucleotide_chain(chain, structure, C)));
    }

    template <class PolynucleotideChain>
    PolynucleotideChain&
    T_Nucleic_acid_representation<PolynucleotideChain>::get_chain(char c)
    {
      assert(this->m_chains.find(c) != this->m_chains.end());
      return this->m_chains.find(c)->second;
    }

    template <class PolynucleotideChain>
    const PolynucleotideChain&
    T_Nucleic_acid_representation<PolynucleotideChain>::get_chain(char c)const
    {
      assert(this->m_chains.find(c) != this->m_chains.end());
      return this->m_chains.find(c)->second;
    }


    template <class PolynucleotideChain>
    PolynucleotideChain&
    T_Nucleic_acid_representation<PolynucleotideChain>::get_the_unique_chain()
    {
      assert(this->m_chains.size() == 1);
      return this->m_chains.begin()->second;
    }

    template <class PolynucleotideChain>
    const PolynucleotideChain&
    T_Nucleic_acid_representation<PolynucleotideChain>::get_the_unique_chain()const
    {
     assert(this->m_chains.size() == 1);
     return this->m_chains.begin()->second;
    }


    template <class PolynucleotideChain>
    std::string&
    T_Nucleic_acid_representation<PolynucleotideChain>::get_name()
    {
      return this->m_name;
    }

    template <class PolynucleotideChain>
    const std::string&
    T_Nucleic_acid_representation<PolynucleotideChain>::get_name()const
    {
      return this->m_name;
    }

    template <class PolynucleotideChain>
    unsigned
    T_Nucleic_acid_representation<PolynucleotideChain>:: 
    get_number_of_embedded_particles()const
    {
      unsigned n = 0;
      for(Polynucleotide_chains_const_iterator it = chains_begin(); it != chains_end(); it++)
	n += it->second.get_number_of_embedded_particles();
      return n;
    }

    template <class PolynucleotideChain>
    bool
    T_Nucleic_acid_representation<PolynucleotideChain>:: 
    is_fully_embedded()const
    {
      for(Polynucleotide_chains_const_iterator it = chains_begin(); it != chains_end(); it++)
	      if(!it->second.is_fully_embedded())
	        return false;
      return true;
    }


    template <class PolynucleotideChain>
    unsigned
    T_Nucleic_acid_representation<PolynucleotideChain>:: 
    get_number_of_particles()const
    {
      unsigned n = 0;
      for(Polynucleotide_chains_const_iterator it = chains_begin(); it != chains_end(); it++) {
	      n += it->second.get_number_of_particles();
      }

      return n;
    }

    template <class PolynucleotideChain>
    unsigned
    T_Nucleic_acid_representation<PolynucleotideChain>:: 
    get_number_of_embedded_bonds()const
    {
      unsigned n = 0;
      for(Polynucleotide_chains_const_iterator it = chains_begin(); it != chains_end(); it++)
	      n += it->second.get_number_of_embedded_bonds();
      return n;
    }

    template <class PolynucleotideChain>
    unsigned
    T_Nucleic_acid_representation<PolynucleotideChain>:: 
    get_number_of_bonds()const
    {
      unsigned n = 0;
      for(Polynucleotide_chains_const_iterator it = chains_begin(); it != chains_end(); it++)
	      n += it->second.get_number_of_bonds();
      return n;
    }

    template <class PolynucleotideChain>
    typename T_Nucleic_acid_representation<PolynucleotideChain>::Polynucleotide_chains_iterator
    T_Nucleic_acid_representation<PolynucleotideChain>::chains_begin()
    {
      return this->m_chains.begin();
    }

    template <class PolynucleotideChain>
    typename T_Nucleic_acid_representation<PolynucleotideChain>::Polynucleotide_chains_iterator
    T_Nucleic_acid_representation<PolynucleotideChain>::chains_end()
    {
      return this->m_chains.end();
    }

    template <class PolynucleotideChain>
    typename T_Nucleic_acid_representation<PolynucleotideChain>::Polynucleotide_chains_const_iterator
    T_Nucleic_acid_representation<PolynucleotideChain>::chains_begin()const
    {
      return this->m_chains.begin();
    }

    template <class PolynucleotideChain>
    typename T_Nucleic_acid_representation<PolynucleotideChain>::Polynucleotide_chains_const_iterator
    T_Nucleic_acid_representation<PolynucleotideChain>::chains_end()const
    {
      return this->m_chains.end();
    }

    template <typename PolynucleotideChain>
    void T_Nucleic_acid_representation<PolynucleotideChain>::statistics(std::ostream& out) const {
      out << "-- -- Number of chains: " << this->get_number_of_chains() << std::endl;
      out << "-- -- Number of residues: " << this->get_total_number_of_residues() << std::endl;
      out << "-- -- Number of particles: " << this->get_number_of_particles() << std::endl;
      out << "-- -- Number of embedded particles: " << this->get_number_of_embedded_particles() << std::endl;
      out << "-- -- Number of bonds: " << this->get_number_of_bonds() << std::endl;
      out << "-- -- Number of embedded bonds: " << this->get_number_of_embedded_bonds() << std::endl;
    }

    
  }//end namespace CSB
}//end namespace SBL
