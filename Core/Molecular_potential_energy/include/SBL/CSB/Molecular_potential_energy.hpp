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
#ifndef _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_HPP_
#define _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_HPP_


/**
   \file Molecular_potential_energy.hpp
   \brief Potential energy calculation of a molecular conformation from its covalent structure.
   \author Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

  <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n

   <b>External Dependency list</b> : 

   \li CGAL
*/

#ifndef _CGAL_CARTESIAN_D_H_
#define _CGAL_CARTESIAN_D_H_
#include <CGAL/Cartesian_d.h>
#endif

#ifndef _STL_VECTOR_
#define _STL_VECTOR_
#include <vector>
#endif

#ifndef _CGAL_UTILITY_H_
#define _CGAL_UTILITY_H_
#include <CGAL/utility.h>
#endif

#ifndef _CGAL_NUMBER_UTILS_H_
#define _CGAL_NUMBER_UTILS_H_
#include <CGAL/number_utils.h>
#endif

namespace SBL
{
  namespace CSB
  {

    //List of classes
    template <class MolecularCovalentStructure>
    class T_Bonded_particles_visitor;
    template <class MolecularCovalentStructure>
    class T_Bond_angles_visitor;
    template <class MolecularCovalentStructure>
    class T_Torsion_angles_visitor;
    template <class MolecularCovalentStructure>
    class T_Unbounded_particles_visitor;

    template <class MolecularCovalentStructure, class MolecularPotentialEnergyParameters>
    class T_Molecular_potential_energy_bond_length_term;
    template <class MolecularCovalentStructure, class MolecularPotentialEnergyParameters>
    class T_Molecular_potential_energy_bond_angle_term;
    template <class MolecularCovalentStructure, class MolecularPotentialEnergyParameters>
    class T_Molecular_potential_energy_torsion_angle_term;
    template <class MolecularCovalentStructure, class MolecularPotentialEnergyParameters>
    class T_Molecular_potential_energy_Lennard_Jones_term;
    template <class MolecularCovalentStructure, class MolecularPotentialEnergyParameters>
    class T_Molecular_potential_energy_electrostatic_term;
    
    template <class Visitor, class Term>
    class T_Molecular_potential_energy_contribution;
    
    template <class EnergyBondedLengthsContribution,
	      class EnergyBondedAnglesContribution,
	      class EnergyTorsionAnglesContribution>
    class T_Molecular_potential_energy_bonded_contribution;


    /**
       \sbl_add_package_main_class{Molecular_potential_energy, T_Unbounded_particles_visitor,
       
       Defines iterator over all distinct pairs of particles.,

       \details  Defines iterator over all distinct pairs of particles.

       \tparam MolecularCovalentStructure : The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

  }
    */  
    template <class MolecularCovalentStructure>
    class T_Unbounded_particles_visitor
    {
      
    public:
      
      typedef T_Unbounded_particles_visitor<MolecularCovalentStructure> Self;

      class Iterator
      {
      public:
	typedef typename MolecularCovalentStructure::Particle_rep Particle_rep;
	typedef std::ptrdiff_t difference_type; //almost always ptrdif_t
	typedef std::pair<Particle_rep, Particle_rep> value_type; //almost always T
	typedef std::pair<Particle_rep, Particle_rep> reference; //almost always T& or const T&
	typedef std::pair<Particle_rep, Particle_rep>* pointer; //almost always T* or const T*
	typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar
	typedef typename MolecularCovalentStructure::Particles_iterator Particles_iterator;

      private:
	
	const MolecularCovalentStructure* m_C;
	
	Particles_iterator m_inner_it;
	
	Particles_iterator m_outer_it;
	
	Particles_iterator m_end_it;
	
      public:
	
	Iterator(const Iterator& it)
	  : m_C(it.m_C),
	    m_inner_it(it.m_inner_it),
	    m_outer_it(it.m_outer_it),
	    m_end_it(it.m_end_it)
	{}
	
	Iterator(const MolecularCovalentStructure* C, const Particles_iterator& inner_it, const Particles_iterator& outer_it, const Particles_iterator& end_it)
	  : m_C(C),
	    m_inner_it(inner_it),
	    m_outer_it(outer_it),
	    m_end_it(end_it)
	{}
	
	Iterator& operator=(const Iterator& it)
	{
	  this->m_C = it.m_C;
	  this->m_inner_it = it.m_inner_it;
	  this->m_outer_it = it.m_outer_it;
	  this->m_end_it = it.m_end_it;
	  return *this;
	}

	static Iterator make_begin(const MolecularCovalentStructure& C)
	{
	  Iterator it(&C, C.particles_begin(), C.particles_begin(), C.particles_end());
	  it.m_inner_it++;
	  if(it.m_inner_it != C.particles_end())
	    it.m_inner_it++;
	  return it;
	}

	static Iterator make_end(const MolecularCovalentStructure& C)
	{
	  return Iterator(&C, C.particles_end(), C.particles_end(), C.particles_end());
	}
	  
	bool operator==(const Iterator& it)
	{
	  return this->m_inner_it == it.m_inner_it && this->m_outer_it == it.m_outer_it;
	}
	
	bool operator!=(const Iterator& it)
	{
	  return this->m_inner_it != it.m_inner_it || this->m_outer_it != it.m_outer_it;
	}
	
	Iterator& operator++()
	{
	  //If already at the end, do nothing
	  if(this->m_inner_it == this->m_end_it || this->m_outer_it == this->m_end_it)
	    return *this;
	  
	  this->m_inner_it++;
	  //If not at the inner end, do nothing more
	  if(this->m_inner_it != this->m_end_it)
	    return *this;

	  //Otherwise, increment the outer iterator
	  this->m_outer_it++;
	  this->m_inner_it = this->m_outer_it;
	  
	  //If at the end, do nothing more
	  if(this->m_outer_it == this->m_end_it)
	    return *this;

	  //Iterate over inner iterator until unbounded particles are found
	  do
	    {
	      this->m_inner_it++;
	    }
	  while(this->m_inner_it != this->m_end_it &&
		this->m_C->get_bond_rep(*this->m_outer_it, *this->m_inner_it).first);

	  //If at the end, set the outer iterator to the end.
	  if(this->m_inner_it == this->m_end_it)
	    this->m_outer_it = this->m_end_it;

	  return *this;	   
	}
	
	friend Iterator& operator++(Iterator& it, int)
	{
	  return ++it;
	}
	reference operator*() const
	{
	  return std::make_pair(*this->m_outer_it, *this->m_inner_it);
	}
      };

    public:

      static inline Iterator begin(const MolecularCovalentStructure& C);

      static inline Iterator end(const MolecularCovalentStructure& C);
      
    };//end class T_Unbounded_particles_visitor


    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Bonded_particles_visitor,
       
       Defines iterator over the bonds of a covalent structure.,

       \details Defines iterator over the bonds of a covalent structure.

       \tparam MolecularCovalentStructure : The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

  }
    */  
    template <class MolecularCovalentStructure>
    class T_Bonded_particles_visitor
    {
      
    public:
      
      typedef T_Bonded_particles_visitor<MolecularCovalentStructure> Self;

      typedef typename MolecularCovalentStructure::Bonds_iterator Iterator;

    public:

      static inline Iterator begin(const MolecularCovalentStructure& C);

      static inline Iterator end(const MolecularCovalentStructure& C);
      
    };//end class T_Bonded_particles_visitor


    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Bond_angles_visitor,
       
       Defines iterator over the bond angles of a covalent structure.,

       \details Defines iterator over the bond angles of a covalent structure.

       \tparam MolecularCovalentStructure : The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

  }
    */  
    template <class MolecularCovalentStructure>
    class T_Bond_angles_visitor
    {
      
    public:
      
      typedef T_Bond_angles_visitor<MolecularCovalentStructure> Self;

      typedef typename MolecularCovalentStructure::Bond_angles_iterator Iterator;

    public:

      static inline Iterator begin(const MolecularCovalentStructure& C);

      static inline Iterator end(const MolecularCovalentStructure& C);
      
    };//end class T_Bond_angles_visitor



    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Torsion_angles_visitor,
       
       Defines iterator over the bond angles of a covalent structure.,

       \details Defines iterator over the bond angles of a covalent structure.

       \tparam MolecularCovalentStructure : The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

  }
    */  
    template <class MolecularCovalentStructure>
    class T_Torsion_angles_visitor
    {
      
    public:
      
      typedef T_Torsion_angles_visitor<MolecularCovalentStructure> Self;

      typedef typename MolecularCovalentStructure::Torsion_angles_iterator Iterator;

    public:

      static inline Iterator begin(const MolecularCovalentStructure& C);

      static inline Iterator end(const MolecularCovalentStructure& C);
      
    };//end class T_Torsion_angles_visitor


    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_bond_length_term,
       
       Defines the standard term associated to the bond length contribution.,

       \details Defines the standard term associated to the bond length contribution.

       \tparam MolecularCovalentStructure : The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure

       \tparam MolecularPotentialEnergyParameters : Class defining the parameters of the associated force field as defined in the package sbl-ref_package{MolecularPotentialEnergyParameters}

  }
    */  
    template <class MolecularCovalentStructure, class MolecularPotentialEnergyParameters>
    class T_Molecular_potential_energy_bond_length_term
    {
      
    public:
      
      typedef T_Molecular_potential_energy_bond_length_term<MolecularCovalentStructure,
							    MolecularPotentialEnergyParameters> Self;

      typedef typename MolecularCovalentStructure::FT FT;
      
      typedef typename MolecularCovalentStructure::Bond_rep Bond_rep;

    public:

      inline FT operator()(const MolecularCovalentStructure& C, const Bond_rep& bond)const;
      
    };//end class T_Molecular_potential_energy_bond_length_term


    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_bond_angle_term,
       
       Defines the standard term associated to the bond angle contribution.,

       \details Defines the standard term associated to the bond angle contribution.

       \tparam MolecularCovalentStructure : The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure

       \tparam MolecularPotentialEnergyParameters : Class defining the parameters of the associated force field as defined in the package sbl-ref_package{MolecularPotentialEnergyParameters}

  }
    */  
    template <class MolecularCovalentStructure, class MolecularPotentialEnergyParameters>
    class T_Molecular_potential_energy_bond_angle_term
    {
      
    public:
      
      typedef T_Molecular_potential_energy_bond_angle_term<MolecularCovalentStructure,
							   MolecularPotentialEnergyParameters> Self;

      typedef typename MolecularCovalentStructure::FT             FT;
      
      typedef typename MolecularCovalentStructure::Bond_angle_rep Bond_angle_rep;

    public:

      inline FT operator()(const MolecularCovalentStructure& C, const Bond_angle_rep& angle)const;
      
    };//end class T_Molecular_potential_energy_bond_angle_term

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_torsion_angle_term,
       
       Defines the standard term associated to the torsion angle contribution.,

       \details Defines the standard term associated to the torsion angle contribution.

       \tparam MolecularCovalentStructure : The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure

       \tparam MolecularPotentialEnergyParameters : Class defining the parameters of the associated force field as defined in the package sbl-ref_package{MolecularPotentialEnergyParameters}

  }
    */  
    template <class MolecularCovalentStructure, class MolecularPotentialEnergyParameters>
    class T_Molecular_potential_energy_torsion_angle_term
    {
      
    public:
      
      typedef T_Molecular_potential_energy_torsion_angle_term<MolecularCovalentStructure,
							   MolecularPotentialEnergyParameters> Self;

      typedef typename MolecularCovalentStructure::FT FT;
      
      typedef typename MolecularCovalentStructure::Torsion_angle_rep Torsion_angle_rep;

    public:

      inline FT operator()(const MolecularCovalentStructure& C, const Torsion_angle_rep& angle)const;
      
    };//end class T_Molecular_potential_energy_torsion_angle_term

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_Lennard_Jones_term,
       
       Defines the standard term associated to the Lennard Jones contribution.,

       \details Defines the standard term associated to the Lennard Jones contribution.

       \tparam MolecularCovalentStructure : The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure

       \tparam MolecularPotentialEnergyParameters : Class defining the parameters of the associated force field as defined in the package sbl-ref_package{MolecularPotentialEnergyParameters}

  }
    */  
    template <class MolecularCovalentStructure, class MolecularPotentialEnergyParameters>
    class T_Molecular_potential_energy_Lennard_Jones_term
    {
      
    public:
      
      typedef T_Molecular_potential_energy_Lennard_Jones_term<MolecularCovalentStructure,
							      MolecularPotentialEnergyParameters> Self;

      typedef typename MolecularCovalentStructure::FT FT;
      
      typedef typename MolecularCovalentStructure::Particle_rep Particle_rep;

    public:

      inline FT operator()(const MolecularCovalentStructure& C, const std::pair<Particle_rep, Particle_rep>& p)const;
      
    };//end class T_Molecular_potential_energy_Lennard_Jones_term

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_electrostatic_term,
       
       Defines a standard term associated to the electrostatic contribution.,

       \details Defines a standard term associated to the electrostatic contribution.

       \tparam MolecularCovalentStructure : The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure

       \tparam MolecularPotentialEnergyParameters : Class defining the parameters of the associated force field as defined in the package sbl-ref_package{MolecularPotentialEnergyParameters}

  }
    */  
    template <class MolecularCovalentStructure, class MolecularPotentialEnergyParameters>
    class T_Molecular_potential_energy_electrostatic_term
    {
      
    public:
      
      typedef T_Molecular_potential_energy_electrostatic_term<MolecularCovalentStructure,
							      MolecularPotentialEnergyParameters> Self;

      typedef typename MolecularCovalentStructure::FT FT;
      
      typedef typename MolecularCovalentStructure::Particle_rep Particle_rep;

    public:

      inline FT operator()(const MolecularCovalentStructure& C, const std::pair<Particle_rep, Particle_rep>& p)const;
      
    };//end class T_Molecular_potential_energy_electrostatic_term

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_contribution,
       
       Contribution of an energy term to the potential energy function.,

       \details It uses the Visitor for iterating over all interesting
       tuples of particles for computing the term given by Term.

       \tparam Visitor : model of a class defining the Iterator type\,
       the begin() and end() static methods for iterating over all
       interesting tuples of particles

       \tparam Term : model of functor taking a tuple of particles as
  input and returning their contribution to the energy function for
  the given term.

  }
    */  
    template <class Visitor, class Term>
    class T_Molecular_potential_energy_contribution
    {
      
    public:

      typedef T_Molecular_potential_energy_contribution<Visitor, Term> Self;

      typedef typename Term::FT                                        FT;
           
    public:

      template <class Conformation>
      inline FT operator()(const Conformation& C)const;
	
    };//end class T_Molecular_potential_energy_contribution
    
 
    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_bonded_contribution,
       
       Contribution of all bonded energy terms to the potential energy function.,

       \details It combines the three contributions to the energy
       function related to bonded lengths\, bonded angles and torsion
       angles.

       \tparam EnergyBondedLengthsContribution : model of contribution from bonded lengths.

       \tparam EnergyBondedAnglesContribution : model of contribution from bonded angles.

       \tparam EnergyTorsionAnglesContribution : model of contribution from torsion angles.
  }
    */  
    template <class EnergyBondedLengthsContribution, class EnergyBondedAnglesContribution, class EnergyTorsionAnglesContribution>
    class T_Molecular_potential_energy_bonded_contribution
    {
      
    public:

      typedef T_Molecular_potential_energy_bonded_contribution<EnergyBondedLengthsContribution,
							       EnergyBondedAnglesContribution,
							       EnergyTorsionAnglesContribution> Self;

      typedef typename EnergyBondedLengthsContribution::FT                                      FT;

    private:

      EnergyBondedLengthsContribution m_bond_lengths_contribution;

      EnergyBondedAnglesContribution  m_bond_angles_contribution;

      EnergyTorsionAnglesContribution m_torsion_angles_contribution;
           
    public:

      template <class Conformation>
      inline FT operator()(const Conformation& C)const;

      template <class Conformation>
      inline FT get_bond_lengths_contribution(const Conformation& C)const;

      template <class Conformation>
      inline FT get_bond_angles_contribution(const Conformation& C)const;

      template <class Conformation>
      inline FT get_torsion_angles_contribution(const Conformation& C)const;
	
    };//end class T_Molecular_potential_energy_bonded_contribution
    
   //Implementation    

    template <class Visitor, class Term>
    template <class Conformation>
    typename T_Molecular_potential_energy_contribution<Visitor, Term>::FT
    T_Molecular_potential_energy_contribution<Visitor, Term>::operator()(const Conformation& C)const
    {
      FT energy = 0;
      Term term;
      for(typename Visitor::Iterator it = Visitor::begin(C); it != Visitor::end(C); it++)
	energy += term(C, *it);

      return energy;
    }

    template <class EnergyBondedLengthsContribution, class EnergyBondedAnglesContribution, class EnergyTorsionAnglesContribution>
    template <class Conformation>
    typename T_Molecular_potential_energy_bonded_contribution<EnergyBondedLengthsContribution, EnergyBondedAnglesContribution, EnergyTorsionAnglesContribution>::FT
    T_Molecular_potential_energy_bonded_contribution<EnergyBondedLengthsContribution, EnergyBondedAnglesContribution, EnergyTorsionAnglesContribution>::operator()(const Conformation& C)const
    {
      return
	this->get_bond_lengths_contribution(C) +
	this->get_bond_angles_contribution(C) +
	this->get_torsion_angles_contribution(C);
    }

    template <class EnergyBondedLengthsContribution, class EnergyBondedAnglesContribution, class EnergyTorsionAnglesContribution>
    template <class Conformation>
    typename T_Molecular_potential_energy_bonded_contribution<EnergyBondedLengthsContribution, EnergyBondedAnglesContribution, EnergyTorsionAnglesContribution>::FT
    T_Molecular_potential_energy_bonded_contribution<EnergyBondedLengthsContribution, EnergyBondedAnglesContribution, EnergyTorsionAnglesContribution>::get_bond_lengths_contribution(const Conformation& C)const
    {
      return this->m_bond_lengths_contribution(C);
    }

    template <class EnergyBondedLengthsContribution, class EnergyBondedAnglesContribution, class EnergyTorsionAnglesContribution>
    template <class Conformation>
    typename T_Molecular_potential_energy_bonded_contribution<EnergyBondedLengthsContribution, EnergyBondedAnglesContribution, EnergyTorsionAnglesContribution>::FT
    T_Molecular_potential_energy_bonded_contribution<EnergyBondedLengthsContribution, EnergyBondedAnglesContribution, EnergyTorsionAnglesContribution>::get_bond_angles_contribution(const Conformation& C)const
    {
      return this->m_bond_angles_contribution(C);
    }

    template <class EnergyBondedLengthsContribution, class EnergyBondedAnglesContribution, class EnergyTorsionAnglesContribution>
    template <class Conformation>
    typename T_Molecular_potential_energy_bonded_contribution<EnergyBondedLengthsContribution, EnergyBondedAnglesContribution, EnergyTorsionAnglesContribution>::FT
    T_Molecular_potential_energy_bonded_contribution<EnergyBondedLengthsContribution, EnergyBondedAnglesContribution, EnergyTorsionAnglesContribution>::get_torsion_angles_contribution(const Conformation& C)const
    {
      return this->m_torsion_angles_contribution(C);
    }
    
    template <class MolecularCovalentStructure>
    typename T_Bonded_particles_visitor<MolecularCovalentStructure>::Iterator
    T_Bonded_particles_visitor<MolecularCovalentStructure>::begin(const MolecularCovalentStructure& C)
    {
      return C.bonds_begin();
    }
    
    template <class MolecularCovalentStructure>
    typename T_Bonded_particles_visitor<MolecularCovalentStructure>::Iterator
    T_Bonded_particles_visitor<MolecularCovalentStructure>::end(const MolecularCovalentStructure& C)
    {
      return C.bonds_end();
    }
    
    template <class MolecularCovalentStructure>
    typename T_Bond_angles_visitor<MolecularCovalentStructure>::Iterator
    T_Bond_angles_visitor<MolecularCovalentStructure>::begin(const MolecularCovalentStructure& C)
    {
      return C.bond_angles_begin();
    }
    
    template <class MolecularCovalentStructure>
    typename T_Bond_angles_visitor<MolecularCovalentStructure>::Iterator
    T_Bond_angles_visitor<MolecularCovalentStructure>::end(const MolecularCovalentStructure& C)
    {
      return C.bond_angles_end();
    }
    
    template <class MolecularCovalentStructure>
    typename T_Torsion_angles_visitor<MolecularCovalentStructure>::Iterator
    T_Torsion_angles_visitor<MolecularCovalentStructure>::begin(const MolecularCovalentStructure& C)
    {
      return C.torsion_angles_begin();
    }
    
    template <class MolecularCovalentStructure>
    typename T_Torsion_angles_visitor<MolecularCovalentStructure>::Iterator
    T_Torsion_angles_visitor<MolecularCovalentStructure>::end(const MolecularCovalentStructure& C)
    {
      return C.torsion_angles_end();
    }
    
    template <class MolecularCovalentStructure>
    typename T_Unbounded_particles_visitor<MolecularCovalentStructure>::Iterator
    T_Unbounded_particles_visitor<MolecularCovalentStructure>::begin(const MolecularCovalentStructure& C)
    {
      return Iterator::make_begin(C);
    }
    
    template <class MolecularCovalentStructure>
    typename T_Unbounded_particles_visitor<MolecularCovalentStructure>::Iterator
    T_Unbounded_particles_visitor<MolecularCovalentStructure>::end(const MolecularCovalentStructure& C)
    {
      return Iterator::make_end(C);
    }
    
    template <class MolecularCovalentStructure, class MolecularPotentialEnergyParameters>
    typename T_Molecular_potential_energy_bond_length_term<MolecularCovalentStructure, MolecularPotentialEnergyParameters>::FT
    T_Molecular_potential_energy_bond_length_term<MolecularCovalentStructure, MolecularPotentialEnergyParameters>::operator()(const MolecularCovalentStructure& C, const Bond_rep& bond)const
    {
      FT d = C.get_distance(C.get_particle_rep(bond, 0), C.get_particle_rep(bond, 1)) -
	MolecularPotentialEnergyParameters::get_equilibrium_bond_length
	(C,
	 C.get_particle_rep(bond, 0),
	 C.get_particle_rep(bond, 1));
      
      return d*d*MolecularPotentialEnergyParameters::get_bond_length_force_constant
	(C,
	 C.get_particle_rep(bond, 0),
	 C.get_particle_rep(bond, 1));
    }
    
    template <class MolecularCovalentStructure, class MolecularPotentialEnergyParameters>
    typename T_Molecular_potential_energy_bond_angle_term<MolecularCovalentStructure, MolecularPotentialEnergyParameters>::FT
    T_Molecular_potential_energy_bond_angle_term<MolecularCovalentStructure, MolecularPotentialEnergyParameters>::operator()(const MolecularCovalentStructure& C, const Bond_angle_rep& angle)const
    {
      FT d = C.get_bond_angle(angle) -
	MolecularPotentialEnergyParameters::get_equilibrium_bond_angle
	(C,
	 C.get_particle_rep(angle, 0),
	 C.get_particle_rep(angle, 1),
	 C.get_particle_rep(angle, 2));
      
      return d*d*MolecularPotentialEnergyParameters::get_bond_angle_force_constant
	(C,
	 C.get_particle_rep(angle, 0),
	 C.get_particle_rep(angle, 1),
	 C.get_particle_rep(angle, 2));
    }
    
    template <class MolecularCovalentStructure, class MolecularPotentialEnergyParameters>
    typename T_Molecular_potential_energy_torsion_angle_term<MolecularCovalentStructure, MolecularPotentialEnergyParameters>::FT
    T_Molecular_potential_energy_torsion_angle_term<MolecularCovalentStructure, MolecularPotentialEnergyParameters>::operator()(const MolecularCovalentStructure& C, const Torsion_angle_rep& angle)const
    {
      //The formula can be found at : http://archive.ambermd.org/201010/0076.html
      FT energy = 0;
      
      FT phi = C.get_torsion_angle(angle);
		  
      unsigned N = MolecularPotentialEnergyParameters::get_torsional_number_of_terms
	(C,
	 C.get_particle_rep(angle, 0),
	 C.get_particle_rep(angle, 1),
	 C.get_particle_rep(angle, 2),
	 C.get_particle_rep(angle, 3));

      unsigned IDIVF = MolecularPotentialEnergyParameters::get_torsional_barrier_divider
	(C,
	 C.get_particle_rep(angle, 0),
	 C.get_particle_rep(angle, 1),
	 C.get_particle_rep(angle, 2),
	 C.get_particle_rep(angle, 3));
		
      for(unsigned n = 0; n < N; n++)
	{
	  unsigned PN = MolecularPotentialEnergyParameters::get_torsional_barrier_periodicity
	(C,
	 C.get_particle_rep(angle, 0),
	 C.get_particle_rep(angle, 1),
	 C.get_particle_rep(angle, 2),
	 C.get_particle_rep(angle, 3),
	 n);
	  FT PK = MolecularPotentialEnergyParameters::get_torsional_half_barrier_height
	(C,
	 C.get_particle_rep(angle, 0),
	 C.get_particle_rep(angle, 1),
	 C.get_particle_rep(angle, 2),
	 C.get_particle_rep(angle, 3),
	 n);
	  FT PHASE = MolecularPotentialEnergyParameters::get_torsional_phase_shift_angle
	(C,
	 C.get_particle_rep(angle, 0),
	 C.get_particle_rep(angle, 1),
	 C.get_particle_rep(angle, 2),
	 C.get_particle_rep(angle, 3),
	 n);

	  energy += PK/IDIVF*std::cos(PN*phi - PHASE);
	}
	    
      return energy;
    }
    
    template <class MolecularCovalentStructure, class MolecularPotentialEnergyParameters>
    typename T_Molecular_potential_energy_Lennard_Jones_term<MolecularCovalentStructure, MolecularPotentialEnergyParameters>::FT
    T_Molecular_potential_energy_Lennard_Jones_term<MolecularCovalentStructure, MolecularPotentialEnergyParameters>::operator()(const MolecularCovalentStructure& C, const std::pair<Particle_rep, Particle_rep>& p)const
    {
      FT distance6 = C.get_squared_distance(p.first, p.second);
      distance6 *= distance6*distance6;
      
      return
	4*
	(MolecularPotentialEnergyParameters::get_Lennard_Jones_repulsive_constant(C, p.first, p.second)/distance6 +
	 MolecularPotentialEnergyParameters::get_Lennard_Jones_attractive_constant(C, p.first, p.second))/distance6;
    }
    
    template <class MolecularCovalentStructure, class MolecularPotentialEnergyParameters>
    typename T_Molecular_potential_energy_electrostatic_term<MolecularCovalentStructure, MolecularPotentialEnergyParameters>::FT
    T_Molecular_potential_energy_electrostatic_term<MolecularCovalentStructure, MolecularPotentialEnergyParameters>::operator()(const MolecularCovalentStructure& C, const std::pair<Particle_rep, Particle_rep>& p)const
    {
      FT rij = C.get_distance(p.first, p.second);
      FT qi  = MolecularPotentialEnergyParameters::get_electrostatic_charge(C, p.first);
      FT qj  = MolecularPotentialEnergyParameters::get_electrostatic_charge(C, p.second);
      FT eps0  = MolecularPotentialEnergyParameters::get_electrostatic_screening(C, p.first, p.second);

      return qi*qj/(4*CGAL_PI*eps0*rij);
    }

  }//end namespace CSB

}//end namespace SBL

#endif
