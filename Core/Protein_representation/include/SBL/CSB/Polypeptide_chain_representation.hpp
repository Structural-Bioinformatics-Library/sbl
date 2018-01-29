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

#ifndef _SBL_CSB_POLYPEPTIDE_CHAIN_REPRESENTATION_HPP_
#define _SBL_CSB_POLYPEPTIDE_CHAIN_REPRESENTATION_HPP_

#ifndef _ESBTL_DEFAULT_H_
#define _ESBTL_DEFAULT_H_
#include <ESBTL/default.h>
#endif

#ifndef _ESBTL_CGAL_EPIC_KERNEL_WITH_ATOM_H_
#define _ESBTL_CGAL_EPIC_KERNEL_WITH_ATOM_H_
#include <ESBTL/CGAL/EPIC_kernel_with_atom.h>
#endif

/** \file Polypeptide_chain_representation_loader.hpp
   \brief A convenient wrapper for accessing all important protein information such as: the covalent structure,
   the conformation, the hierarchical info (residues, secondary structure elements, etc...).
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
    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation;

    /**
       \sbl_add_package_main_class{Polypeptide_chain_representation, T_Polypeptide_chain_representation,

       \tparam ParticleTraits Traits class providing the particle type

       \tparam MolecularCovalentStructure Graph representation of a covalent structure.

       \tparam ConformationType Representation of a conformation as a point in dimension D\, where D is three times the number of particles in the conformation.

       }
    */

    template <class ParticleTraits,
              class MolecularCovalentStructure = SBL::CSB::T_Molecular_covalent_structure<SBL::CSB::T_Particle_info_for_proteins<ParticleTraits> >,
              class ConformationType = std::vector<ESBTL::CGAL::EPIC_kernel_with_atom::FT> >
    class T_Polypeptide_chain_representation
    {

      //Types

    public:

      typedef ParticleTraits                                                      Particle_traits;

      typedef MolecularCovalentStructure                                          Molecular_covalent_structure;

      typedef ConformationType                                                    Conformation_type;

      typedef T_Polypeptide_chain_representation<Particle_traits,
                                       Molecular_covalent_structure,
                                       Conformation_type>                         Self;

    public:

      //Internal Classes
      class Atoms_iterator;

      class Incident_atoms_iterator;

      class Back_bone_iterator;

      class Residue_atoms_iterator;

      //Internal types

    private:

      typedef SBL::Models::T_Conformation_traits<ConformationType>                Conformation_traits;

      typedef typename ParticleTraits::Molecular_system                           Molecular_system;

      typedef typename Molecular_system::Model                                    Molecular_model;

      typedef typename Molecular_covalent_structure::Particle_rep                 Particle_rep;

      typedef typename Molecular_covalent_structure::Bond_rep                     Bond_rep;

      typedef typename Molecular_covalent_structure::Particles_iterator           Particles_iterator;

      typedef typename Molecular_covalent_structure::Incident_bonds_iterator      Incident_bonds_iterator;

      typedef std::pair<Particle_rep, Particle_rep>                               Bond_pair;

      typedef typename std::map<unsigned, Particle_rep>                           Model_to_covalent_structure_map;

      //Public types

    public:


      typedef typename ESBTL::CGAL::EPIC_kernel_with_atom::FT                     FT;

      typedef typename Particle_traits::Particle_type                             Atom;

      typedef typename Molecular_system::Residue                                  Residue;

      typedef typename Molecular_model::Residues_iterator                         Residues_iterator;

      typedef typename Molecular_model::Residues_const_iterator                   Residues_const_iterator;

      //! \name Attributes
      //! @{

    private:

      //! Contains the hierarchical info for proteins (SSE, Residues, Atoms)
      const Molecular_model&                 m_model;

      //! The covalent structure of the protein
      const Molecular_covalent_structure&    m_structure;

      //! The conformation of the protein
      Conformation_type               m_conformation;

      //! The mapping from an ESBTL atom to its vertex in the covalent structure
      Model_to_covalent_structure_map m_atom_map;

      //! The N-terminal residue of the chain
      const Residue*                  m_N_terminal;

      //! The C-terminal residue of the chain
      const Residue*                  m_C_terminal;

      //! @}
      //! \name Constructors
      //! @{

    public:

      T_Polypeptide_chain_representation() {};

      T_Polypeptide_chain_representation(const Molecular_model& m,
                                         const Molecular_covalent_structure& s,
                                         const Conformation_type& c)
        : m_model(m),
          m_structure(s),
          m_conformation(c)
      {
        this->build_model_to_covalent_structure_mapping();
        this->find_N_and_C_terminal_residues();
      };

      //! @}
      //! \name Operators
      //! @{

    private:

      //! \fn Particle_type* operator[](Particle_rep& p)
      //! \brief Operator for allowing access to a particle given it's index
      //! in the covalent structure.
      //! \param p Reference to the representation of the particle (or index)
      //! in the covalent structure.
      //! \return Return a pointer to the particle in question. This in terms allows
      //! access to all the particle information through it's dedicated accessors.
      inline const Atom* operator[](const Particle_rep& p) const; 

      //! \fn Bond_pair get_particles(const Bond_rep& b) const
      //! \brief Function to get the particle representations from a bond.
      //! \param b Reference to the representation of a bond
      //! in the covalent structure.
      //! \return Return a pair of particle representations (which are ment to be handled internally)
      inline Bond_pair get_particles(const Bond_rep& b) const;

      //! @}
      //! \name Accessors
      //! @{

    public:

      //! \fn FT get_x(const Atom& a)
      //! \brief Operator for allowing access to the x coordinate of a particle
      //! in the current conformation
      //! \param a Reference to the particle in question 
      //! \return Return it's x coordinate as float type
      inline FT get_x(const Atom& a)const;

      //! \fn FT get_y(const Atom& a)
      //! \brief Operator for allowing access to the y coordinate of a particle
      //! in the current conformation
      //! \param a Reference to the particle in question 
      //! \return Return it's y coordinate as float type
      inline FT get_y(const Atom& a)const;

      //! \fn FT get_z(Atom& a)
      //! \brief Operator for allowing access to the z coordinate of a particle
      //! in the current conformation
      //! \param a Reference to the particle in question 
      //! \return Return it's z coordinate as float type
      inline FT get_z(const Atom& a)const;

      //! @}
      //! \name Modifiers
      //! @{

    public:

      //! \fn void set_conformation(Conformation_type& C)
      //! \brief Modify the conformation
      //! \param p Reference to the new conformation 
      inline void set_conformation(Conformation_type& C);

      //! @}
      //! \name Internal modifiers
      //! @{

    private:

      //! \fn void build_model_to_covalent_structure_mapping(void)
      //! \brief Build the mapping from the ESBTL atoms to their vertices in the
      //! covalent structure
      inline void build_model_to_covalent_structure_mapping(void);

      //! \fn void find_N_and_C_terminal_residues(void)
      //! \brief Find the N and C terminal residues for later computations
      inline void find_N_and_C_terminal_residues(void);

      //! @}
      //! \name Iterators
      //! @{

    private:

      //! \fn Particles_iterator particles_begin()
      //! \brief For simplifying access to the covalent structure
      //! iterators.
      //! \return Return the begin iterator for particles from the covalent structure.
      inline Particles_iterator particles_begin()const;

      //! \fn Particles_iterator particles_end()
      //! \brief For simplifying access to the covalent structure
      //! iterators.
      //! \return Return the end iterator for particles from the covalent structure.
      inline Particles_iterator particles_end()const;

      //! \fn Incident_atoms_iterator incident_atoms_begin(const Particle_rep& p) const 
      //! \brief Internal function to initialize incident atoms iterator with a particle rep.
      //! \param p Reference to the representation of a particle
      //! in question.
      //! \return Return the begin iterator for the incident atoms of p
      inline Incident_atoms_iterator incident_atoms_begin(const Particle_rep& p) const;

      //! \fn Incident_atoms_iterator incident_atoms_end(const Particle_rep& p) const 
      //! \brief Internal function to initialize incident atoms iterator with a particle rep.
      //! \param p Reference to the representation of a particle
      //! in question.
      //! \return Return the end iterator for the incident atoms of p
      inline Incident_atoms_iterator incident_atoms_end(const Particle_rep& p) const;


    public:

      //! \fn Incident_atoms_iterator incident_atoms_begin(const Atom& a) const 
      //! \brief Function to initialize incident atoms iterator.
      //! \param a Reference to the atom in question.
      //! \return Return the begin iterator for the incident atoms of a
      inline Incident_atoms_iterator incident_atoms_begin(const Atom& a) const;

      //! \fn Incident_atoms_iterator incident_atoms_end(const Atom& p) const 
      //! \brief Function to initialize incident atoms iterator.
      //! \param a Reference to the atom in question.
      //! \return Return the end iterator for the incident atoms of a
      inline Incident_atoms_iterator incident_atoms_end(const Atom& a) const;

      //! \fn Residues_iterator residues_begin()
      //! \brief For iterating on residues.
      //! \return Return the begin iterator for residues.
      inline Residues_iterator residues_begin(); 

      //! \fn Residues_iterator residues_end()
      //! \brief For iterating on residues.
      //! \return Return the end iterator for residues.
      inline Residues_iterator residues_end(); 

      //! \fn Atoms_iterator atoms_begin()
      //! \brief For iterating on atoms.
      //! \return Return the begin iterator for atoms.
      inline Atoms_iterator atoms_begin()const; 

      //! \fn Atoms_iterator atoms_end()
      //! \brief For iterating on atoms.
      //! \return Return the end iterator for atoms.
      inline Atoms_iterator atoms_end()const; 

      //! \fn Residue_atoms_iterator atoms_begin(Residue& res)
      //! \brief For iterating on atoms of a residue.
      //! \return Return the begin iterator for atoms.
      inline Residue_atoms_iterator atoms_begin(Residue& res) const; 

      //! \fn Residue_atoms_iterator atoms_end(Residue& res)
      //! \brief For iterating on atoms of a residue.
      //! \return Return the end iterator for atoms.
      inline Residue_atoms_iterator atoms_end(Residue& res) const; 

      //! \fn Back_bone_iterator back_bone_begin()
      //! \brief For iterating on the back bone of the protein.
      //! \return Return the begin iterator for the back bone.
      inline Back_bone_iterator back_bone_begin() const;

      //! \fn Back_bone_iterator back_bone_end()
      //! \brief For iterating on the back bone of the protein.
      //! \return Return the end iterator for the back bone.
      inline Back_bone_iterator back_bone_end() const; 
    };//end class T_Polypeptide_chain_representation

    //Implementation

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Atoms_iterator
    {
    public:

      typedef std::ptrdiff_t            difference_type; //almost always ptrdif_t
      typedef Atom                      value_type; //almost always T
      typedef Atom                      reference; //almost always T& or const T&
      typedef Atom*                     pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar

    private:

      const Self* m_P;

      Particles_iterator m_p_it;

      Particles_iterator m_end_it;

    public:

      Atoms_iterator(const Atoms_iterator& it)
        : m_P(it.m_P),
          m_p_it(it.m_p_it),
          m_end_it(it.m_end_it)
      {}

      Atoms_iterator(const Self* P)
        : Atoms_iterator(P, P->particles_begin(), P->particles_end())
      {}

      Atoms_iterator(const Self* P, const Particles_iterator& p_it, const Particles_iterator& end_it)
        : m_P(P),
          m_p_it(p_it),
          m_end_it(end_it)
      {}

      Atoms_iterator& operator=(const Atoms_iterator& it)
      {
        this->m_P = it.m_P;
        this->m_p_it = it.m_p_it;
        this->m_end_it = it.m_end_it;
        return *this;
      }

      bool operator==(const Atoms_iterator& it)const
      {
        return ((this->m_p_it == this->m_end_it && it.m_p_it == it.m_end_it) || (this->m_p_it == it.m_p_it));
      }

      bool operator!=(const Atoms_iterator& it)const
      {
        return !(*this == it);
      }

      Atoms_iterator& operator++()
      {
        if(this->m_p_it == this->m_end_it)
          return *this;

        this->m_p_it++;
        return *this;
      }

      friend Atoms_iterator& operator++(Atoms_iterator& it, int)
      {
        return ++it;
      }

      reference operator*() const
      {
        assert(this->m_p_it != this->m_end_it);
        return *(*this->m_P)[*this->m_p_it];
      }

    };//end class Atoms_iterator


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Incident_atoms_iterator
    {
    public:

      typedef std::ptrdiff_t            difference_type; //almost always ptrdif_t
      typedef Atom                      value_type; //almost always T
      typedef Atom                      reference; //almost always T& or const T&
      typedef Atom*                     pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar

    private:

      const Self* m_P;

      const Particle_rep& m_particle; 

      Incident_bonds_iterator m_b_it;

      Incident_bonds_iterator m_end_it;

    public:

      Incident_atoms_iterator(const Incident_atoms_iterator& it)
        : m_P(it.m_P),
          m_particle(it.m_particle),
          m_b_it(it.m_b_it),
          m_end_it(it.m_end_it)
      {}

      Incident_atoms_iterator(const Self* P, const Particle_rep& particle)
        : Incident_atoms_iterator(P, particle, P->m_structure.incident_bonds_begin(particle), P->m_structure.incident_bonds_end(particle))
      {}

      Incident_atoms_iterator(const Self* P, const Particle_rep& particle, Incident_bonds_iterator b_it, Incident_bonds_iterator end_it)
        : m_P(P),
          m_particle(particle),
          m_b_it(b_it),
          m_end_it(end_it)
      {}

      Incident_atoms_iterator& operator=(const Incident_atoms_iterator& it)
      {
        this->m_P = it.m_P;
        this->m_particle = it.m_particle;
        this->m_b_it = it.m_b_it;
        this->m_end_it = it.m_end_it;
        return *this;
      }

      static Incident_atoms_iterator make_end(const Self* P, const Particle_rep& particle)
      {
        return Incident_atoms_iterator(P, particle, P->m_structure.incident_bonds_end(particle), P->m_structure.incident_bonds_end(particle));
      }

      bool operator==(const Incident_atoms_iterator& it)const
      {
        return ((this->m_b_it == this->m_end_it && it.m_b_it == it.m_end_it && this->m_particle == it.m_particle) || (this->m_b_it == it.m_b_it && this->m_particle == it.m_particle));
      }

      bool operator!=(const Incident_atoms_iterator& it)const
      {
        return !(*this == it);
      }

      Incident_atoms_iterator& operator++()
      {
        if(this->m_b_it == this->m_end_it)
          return *this;

        this->m_b_it++;
        return *this;
      }

      friend Incident_atoms_iterator& operator++(Incident_atoms_iterator& it, int)
      {
        return ++it;
      }

      reference operator*() const
      {
        assert(this->m_b_it != this->m_end_it);
        Bond_pair bp = this->m_P->get_particles(*this->m_b_it);
        if(bp.first != this->m_particle)
          return *(*this->m_P)[bp.first];
        return *(*this->m_P)[bp.second];
      }

    };//end class Incident_atoms_iterator


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    class T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::Back_bone_iterator
    {
    public:

      typedef std::ptrdiff_t            difference_type; //almost always ptrdif_t
      typedef Atom                      value_type; //almost always T
      typedef Atom                      reference; //almost always T& or const T&
      typedef Atom*                     pointer; //almost always T* or const T*
      typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar

    private:

      const Self* m_P;

      Particle_rep m_current;

      Particle_rep m_end;

    public:

      Back_bone_iterator(const Back_bone_iterator& it)
        : m_P(it.m_P),
          m_current(it.m_current),
          m_end(it.m_end)
      {}

      Back_bone_iterator(const Self* P, Particle_rep current, Particle_rep end)
        : m_P(P),
          m_current(current),
          m_end(end)
      {}

      Back_bone_iterator& operator=(const Back_bone_iterator& it)
      {
        this->m_P = it.m_P;
        this->m_current = it.m_current;
        this->m_end = it.m_end;
        return *this;
      }

      static Back_bone_iterator make_begin(const Self* P)
      {
        Particle_rep begin, end;

        for(typename Residue::Atoms_const_iterator a_it = P->m_N_terminal->atoms_begin();
            a_it != P->m_N_terminal->atoms_end();
            a_it++)
          if(a_it->atom_name().compare("N") == 0)
            {
              begin = P->m_atom_map.at(a_it->atom_serial_number());
              
              std::cout << "Begin: " << a_it->residue().residue_sequence_number()
                        << " " << a_it->atom_name() << " " << a_it->atom_serial_number()
                        << " " << a_it->temperature_factor() << std::endl;

              std::cout << "Through map: " << (*P)[begin]->residue().residue_sequence_number() << " " 
                        << (*P)[begin]->atom_name() << " " << (*P)[begin]->atom_serial_number()
                        << " " << (*P)[begin]->temperature_factor() << std::endl;
            }
        
        for(typename Residue::Atoms_const_iterator a_it = P->m_C_terminal->atoms_begin();
            a_it != P->m_C_terminal->atoms_end();
            a_it++)
          if(a_it->atom_name().compare("C") == 0)
            {
              end = P->m_atom_map.at(a_it->atom_serial_number());
              std::cout << "End: " << a_it->residue().residue_sequence_number()
                        << " " << a_it->atom_name() << " " << a_it->atom_serial_number()
                        << " " << a_it->temperature_factor() << std::endl;

              std::cout << "Through map: " << (*P)[end]->residue().residue_sequence_number() << " " 
                        << (*P)[end]->atom_name() << " " << (*P)[end]->atom_serial_number()
                        << " " << (*P)[end]->temperature_factor() << std::endl;
            }
        
        return Back_bone_iterator(P, begin, end);
      }

      static Back_bone_iterator make_end(const Self* P)
      {
        Particle_rep end;

        for(typename Residue::Atoms_const_iterator a_it = P->m_C_terminal->atoms_begin();
            a_it != P->m_C_terminal->atoms_end();
            a_it++)
          if(a_it->atom_name().compare("C") == 0)
            end = P->m_atom_map.at(a_it->atom_serial_number());

        return Back_bone_iterator(P, end, end);
      }

      bool operator==(const Back_bone_iterator& it)const
      {
        return ((this->m_current == this->m_end && it.m_current == it.m_end) || (this->m_current == it.m_current));
      }

      bool operator!=(const Back_bone_iterator& it)const
      {
        return !(*this == it);
      }

      Back_bone_iterator& operator++()
      {
        if(this->m_current == this->m_end)
          return *this;

        //We get the current atom name
        std::string current_atom = (*this->m_P)[this->m_current]->atom_name();
        std::string next_atom;

        //We want to iterate on the back bone in the correct order
        if(current_atom.compare("N") == 0)
          next_atom = "CA";
        else if(current_atom.compare("CA") == 0)
          next_atom = "C";
        else
          next_atom = "N";

        for(Incident_atoms_iterator a_it = this->m_P->incident_atoms_begin(m_current);
            a_it != this->m_P->incident_atoms_end(m_current);
            a_it++)
          {
            std::cout << (*a_it).residue().residue_sequence_number() << std::endl;
            std::cout << current_atom << " " << next_atom << " " << (*a_it).atom_name() << std::endl;
            if(next_atom.compare((*a_it).atom_name()) == 0)
              this->m_current = this->m_P->m_atom_map.at((*a_it).atom_serial_number());
            if((*a_it).residue().residue_sequence_number() == 66)
              std::exit(0);
          }
       
        return *this;
      }

      friend Back_bone_iterator& operator++(Back_bone_iterator& it, int)
      {
        return ++it;
      }

      reference operator*() const
      {
        assert(this->m_current != this->m_end);
        return *(*this->m_P)[m_current];
      }

    };//end class Back_bone_iterator


    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    void
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    build_model_to_covalent_structure_mapping(void)
    {
      for(Particles_iterator it = this->particles_begin();
          it != this->particles_end();
          it++)
        this->m_atom_map[(*this)[*it]->atom_serial_number()] = *it;
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    void
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    find_N_and_C_terminal_residues(void)
    {
      Residues_const_iterator r_it = this->m_model.residues_begin();
      const Residue* r_begin = &*r_it;
      const Residue* r_end = &*r_it;
      r_it++;

      //We cannot guarantee that the model will iterate on residues in the correct order.
      //We therefore have to do this to insure we keep the beginning and ending of the chain.
      for(; r_it != this->m_model.residues_end(); r_it++)
        {
          if(r_it->residue_sequence_number() < r_begin->residue_sequence_number())
            r_begin = &*r_it;

          if(r_it->residue_sequence_number() > r_end->residue_sequence_number())
            r_end = &*r_it;
        }
      this->m_N_terminal = r_begin;
      this->m_C_terminal = r_end;
      std::cout << "Found residues:" << std::endl;
      std::cout << r_begin->residue_sequence_number() << " " << r_begin->residue_name() << std::endl;
      std::cout << r_end->residue_sequence_number() << " " << r_end->residue_name() << std::endl;
      std::cout << "Through atoms (begin): " << std::endl;
      for(typename Residue::Atoms_const_iterator a_it = r_begin->atoms_begin(); a_it != r_begin->atoms_end(); a_it++)
        std::cout << a_it->residue().residue_sequence_number() << " " << a_it->residue().residue_name() << std::endl;
      std::cout << "Through atoms (end): " << std::endl;
      for(typename Residue::Atoms_const_iterator a_it = r_end->atoms_begin(); a_it != r_end->atoms_end(); a_it++)
        std::cout << a_it->residue().residue_sequence_number() << " " << a_it->residue().residue_name() << std::endl;
      
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Atoms_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    atoms_begin() const
    {
      return Atoms_iterator(this);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Atoms_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    atoms_end() const
    {
      return Atoms_iterator(this, this->particles_end(), this->particles_end());
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Particles_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    particles_begin() const
    {
      return this->m_structure.particles_begin();
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Particles_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    particles_end() const
    {
      return this->m_structure.particles_end();
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Incident_atoms_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    incident_atoms_begin(const Particle_rep& p) const
    {
      return Incident_atoms_iterator(this, p);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Incident_atoms_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    incident_atoms_end(const Particle_rep& p) const
    {
      return Incident_atoms_iterator::make_end(this, p);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Incident_atoms_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    incident_atoms_begin(const Atom& a) const
    {
      return Incident_atoms_iterator(this, this->m_atom_map[a.atom_serial_number()]);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Incident_atoms_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    incident_atoms_end(const Atom& a) const
    {
      return Incident_atoms_iterator::make_end(this, this->m_atom_map[a.atom_serial_number()]);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Back_bone_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    back_bone_begin() const
    {
      return Back_bone_iterator::make_begin(this);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Back_bone_iterator
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    back_bone_end() const
    {
      return Back_bone_iterator::make_end(this);
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    const typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Atom*
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    operator[](const Particle_rep& p) const
    {
      return this->m_structure.get_graph()[p].atom; 
    };

    template <class ParticleTraits, class MolecularCovalentStructure, class ConformationType>
    typename T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    Bond_pair
    T_Polypeptide_chain_representation<ParticleTraits, MolecularCovalentStructure, ConformationType>::
    get_particles(const Bond_rep& b) const
    {
      return this->m_structure.get_particles(b);
    };

  }//end namespace CSB
}//end namespace SBL

#endif
