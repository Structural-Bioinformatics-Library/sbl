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

#ifndef _SBL_CSB_MOLECULAR_PRIMITIVE_INTERNAL_COORDINATES_HPP_
#include <SBL/CSB/Molecular_primitive_internal_coordinates.hpp>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/Models/Conformation_traits.hpp>
#endif

#ifndef _BOOST_ITERATOR_FILTER_ITERATOR_HPP_
#define _BOOST_ITERATOR_FILTER_ITERATOR_HPP_
#include <boost/iterator/filter_iterator.hpp>
#endif

namespace SBL
{
  namespace CSB
  {

    //List of classes
    template <class CovalentStructure>
    class T_Bonded_particles_visitor;
    template <class CovalentStructure>
    class T_Bond_angles_visitor;
    template <class CovalentStructure>
    class T_Dihedral_angles_visitor;
    template <class CovalentStructure>
    class T_Improper_angles_visitor;
    template <class CovalentStructure>
    class T_Phi_psi_dihedral_angles_visitor;
    template <class CovalentStructure>
    class T_Unbonded_particles_visitor;
    template <class CovalentStructure, class ConformationType>
    class T_Unbonded_particles_with_threshold_visitor;

    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_bond_length_term_harmonic;
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_bond_angle_term_harmonic;
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_bond_angle_term_Urey_Bradley;
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_torsion_angle_term_harmonic;
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_torsion_angle_term_periodic;
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_torsion_angle_term_Fourier;
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_torsion_angle_term_Ryckaert_Bellemans;
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_cmap_term;
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_Lennard_Jones_term;
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_electrostatic_term;

#ifndef BOOST_NO_CXX11_VARIADIC_TEMPLATES
    template <class Visitor, class Term, typename... Terms>
    class T_Molecular_potential_energy_contribution;
#else    
    template <class Visitor, class Term>
    class T_Molecular_potential_energy_contribution;
#endif
    
    template <class ConformationType,
	      class CovalentStructure,
	      class PotentialEnergyParameters,
	      class EnergyBondedLengthsTerm,
	      class EnergyBondAnglesTerm,
	      class EnergyDihedralAnglesTerm,
	      class EnergyImproperAnglesTerm>
    class T_Molecular_potential_energy_bonded_contribution;
    
#ifndef BOOST_NO_CXX11_VARIADIC_TEMPLATES
    template <class Contribution, typename... Contributions>
    class T_Molecular_potential_energy;
#endif

    /**
       \sbl_add_package_main_class{Molecular_potential_energy, T_Phi_psi_dihedral_angles_visitor,      
       Defines iterator over all successive pairs of dihedrals.,

       \details Defines iterator over all successive pairs of dihedrals.

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       }
    */  
    template <class CovalentStructure>
    class T_Phi_psi_dihedral_angles_visitor
    {
      
    public:
      
      typedef T_Phi_psi_dihedral_angles_visitor<CovalentStructure> Self;
      
      typedef CovalentStructure                               Covalent_structure;

      class Iterator
      {
      public:
	typedef typename CovalentStructure::Torsion_angle_rep Torsion_angle_rep;
	typedef std::ptrdiff_t difference_type; //almost always ptrdif_t
	typedef std::pair<Torsion_angle_rep, Torsion_angle_rep> value_type; //almost always T
	typedef std::pair<Torsion_angle_rep, Torsion_angle_rep> reference; //almost always T& or const T&
	typedef std::pair<Torsion_angle_rep, Torsion_angle_rep>* pointer; //almost always T* or const T*
	typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar
	typedef typename CovalentStructure::Dihedral_angles_iterator Dihedral_angles_iterator;
	typedef typename CovalentStructure::Incident_bonds_iterator Incident_bonds_iterator;

      private:
	
	const CovalentStructure* m_C;
	
	Dihedral_angles_iterator m_torsion_it;
	
	Dihedral_angles_iterator m_tend_it;
	
	Incident_bonds_iterator m_next_it;
	
	Incident_bonds_iterator m_nend_it;

      public:
	
	Iterator(const Iterator& it)
	  : m_C(it.m_C),
	    m_torsion_it(it.m_torsion_it),
	    m_tend_it(it.m_tend_it),
	    m_next_it(it.m_next_it),
	    m_nend_it(it.m_nend_it)
	{}
	
	Iterator(const CovalentStructure* C, const Dihedral_angles_iterator& torsion_it, const Dihedral_angles_iterator& tend_it)
	  : m_C(C),
	    m_torsion_it(torsion_it),
	    m_tend_it(tend_it)
	{
	  if(this->m_torsion_it != this->m_tend_it)
	    {
	      do
		{
		  this->m_nend_it = this->m_C->incident_bonds_end(this->m_C->get_particle_rep(*this->m_torsion_it, 3));
		  this->m_next_it = this->m_C->incident_bonds_begin(this->m_C->get_particle_rep(*this->m_torsion_it, 3));
		  while(this->m_next_it != this->m_nend_it && !this->is_valid_next_bond())
		    this->m_next_it++;

		  if(this->m_next_it == this->m_nend_it)
		    this->m_torsion_it++;
		}
	      while(this->m_torsion_it != this->m_tend_it && this->m_next_it == this->m_nend_it);
	    }
	}
	
      private:

	void set_next_valid_torsion()
	{
	  if(this->m_torsion_it == this->m_tend_it)
	    return;
	  
	  do
	    {
	      this->m_torsion_it++;
	      if(this->m_torsion_it == this->m_tend_it)
		continue;
	      
	      this->m_nend_it = this->m_C->incident_bonds_end(this->m_C->get_particle_rep(*this->m_torsion_it, 3));
	      this->m_next_it = this->m_C->incident_bonds_begin(this->m_C->get_particle_rep(*this->m_torsion_it, 3));
	      while(this->m_next_it != this->m_nend_it && !this->is_valid_next_bond())
		this->m_next_it++;	      
	    }
	  while(this->m_torsion_it != this->m_tend_it && this->m_next_it == this->m_nend_it);
	  
	}

	void set_next_valid_bond()
	{
	  if(this->m_next_it == this->m_nend_it)
	    return;
	  
	  do
	    {
	      this->m_next_it++;
	    }
	  while(this->m_next_it != this->m_nend_it && !this->is_valid_next_bond());	  
	}

	bool is_valid_next_bond()
	{
	  return
	    this->m_C->get_particle_rep(*this->m_next_it, 1) != this->m_C->get_particle_rep(*this->m_torsion_it, 1) &&
	    this->m_C->get_particle_rep(*this->m_next_it, 1) != this->m_C->get_particle_rep(*this->m_torsion_it, 2);
	}
	
      public:
	
	Iterator& operator=(const Iterator& it)
	{
	  this->m_C = it.m_C;
	  this->m_torsion_it = it.m_torsion_it;
	  this->m_tend_it = it.m_tend_it;
	  this->m_next_it = it.m_next_it;
	  this->m_nend_it = it.m_nend_it;
	  return *this;
	}

	static Iterator make_begin(const CovalentStructure& C)
	{
	  return Iterator(&C, C.dihedral_angles_begin(), C.dihedral_angles_end());
	}

	static Iterator make_end(const CovalentStructure& C)
	{
	  return Iterator(&C, C.dihedral_angles_end(), C.dihedral_angles_end());
	}
	  
	bool operator==(const Iterator& it)const
	{
	  return
	    ((this->m_torsion_it == this->m_tend_it || this->m_next_it == this->m_nend_it) &&
	     (it.m_torsion_it == it.m_tend_it || it.m_next_it == it.m_nend_it)) ||
	    (this->m_torsion_it == it.m_torsion_it && this->m_next_it == it.m_next_it);
	}
	
	bool operator!=(const Iterator& it)const
	{
	  return !((*this) == it);
	}
	
	Iterator& operator++()
	{
	  //If already at the end, do nothing
	  if(this->m_torsion_it == this->m_tend_it)
	    return *this;

	  this->set_next_valid_bond();
	  
	  //If not at the next end, do nothing more
	  if(this->m_next_it != this->m_nend_it)
	    return *this;

	  this->set_next_valid_torsion();
	  
	  return *this;	   
	}
	
	friend Iterator& operator++(Iterator& it, int)
	{
	  return ++it;
	}
	reference operator*() const
	{
	  typename CovalentStructure::Bond_rep
	    b1 = this->m_C->get_bond_rep(this->m_C->get_particle_rep(*this->m_torsion_it, 1),
					 this->m_C->get_particle_rep(*this->m_torsion_it, 2)).second;
	  typename CovalentStructure::Bond_rep
	    b2 = this->m_C->get_bond_rep(this->m_C->get_particle_rep(*this->m_torsion_it, 2),
					 this->m_C->get_particle_rep(*this->m_torsion_it, 3)).second;
	  typename CovalentStructure::Bond_rep
	    b3 = *this->m_next_it;
	  
	  typename CovalentStructure::Torsion_angle_rep
	    torsion = this->m_C->get_torsion_angle_rep(b1, b2, b3).second;
	  
	  return std::make_pair(*this->m_torsion_it, torsion);
	}
      };
      
    public:

      static inline Iterator begin(const CovalentStructure& C);

      static inline Iterator end(const CovalentStructure& C);
      
    };//end class T_Phi_psi_dihedral_angles_visitor

    /**
       \sbl_add_package_main_class{Molecular_potential_energy, T_Unbonded_particles_visitor,      
       Defines iterator over all distinct pairs of particles.,

       \details Defines iterator over all distinct pairs of
       particles.

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       }
    */  
    template <class CovalentStructure>
    class T_Unbonded_particles_visitor
    {
      
    public:
      
      typedef T_Unbonded_particles_visitor<CovalentStructure> Self;
      
      typedef CovalentStructure                               Covalent_structure;

      class Iterator
      {
      public:
	typedef typename CovalentStructure::Particle_rep Particle_rep;
	typedef std::ptrdiff_t difference_type; //almost always ptrdif_t
	typedef std::pair<Particle_rep, Particle_rep> value_type; //almost always T
	typedef std::pair<Particle_rep, Particle_rep> reference; //almost always T& or const T&
	typedef std::pair<Particle_rep, Particle_rep>* pointer; //almost always T* or const T*
	typedef std::forward_iterator_tag iterator_category;  //usually std::forward_iterator_tag or similar
	typedef typename CovalentStructure::Particles_iterator Particles_iterator;

      private:
	
	const CovalentStructure* m_C;
	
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
	
	Iterator(const CovalentStructure* C, const Particles_iterator& inner_it, const Particles_iterator& outer_it, const Particles_iterator& end_it)
	  : m_C(C),
	    m_inner_it(inner_it),
	    m_outer_it(outer_it),
	    m_end_it(end_it)
	{}
	
      public:

	bool are_bonded(typename CovalentStructure::Particle_rep p, typename CovalentStructure::Particle_rep q)const
	{	  
	  return this->m_C->get_bond_rep(p, q).first;
	}
	
	Iterator& operator=(const Iterator& it)
	{
	  this->m_C = it.m_C;
	  this->m_inner_it = it.m_inner_it;
	  this->m_outer_it = it.m_outer_it;
	  this->m_end_it = it.m_end_it;
	  return *this;
	}

	static Iterator make_begin(const CovalentStructure& C)
	{
	  Iterator it(&C, C.particles_begin(), C.particles_begin(), C.particles_end());
	  //increments by one to position the inner iterator to the
	  //next valid inner particle.
	  it++;
	  return it;
	}

	static Iterator make_end(const CovalentStructure& C)
	{
	  return Iterator(&C, C.particles_end(), C.particles_end(), C.particles_end());
	}
	  
	bool operator==(const Iterator& it)const
	{
	  return this->m_inner_it == it.m_inner_it && this->m_outer_it == it.m_outer_it;
	}
	
	bool operator!=(const Iterator& it)const
	{
	  return this->m_inner_it != it.m_inner_it || this->m_outer_it != it.m_outer_it;
	}
	
	Iterator& operator++()
	{
	  //If already at the end, do nothing
	  if(this->m_inner_it == this->m_end_it || this->m_outer_it == this->m_end_it)
	    return *this;

	  do
	    {
	      this->m_inner_it++;
	    }
	  while(this->m_inner_it != this->m_end_it && this->m_C->are_1_2(*this->m_inner_it, *this->m_outer_it));
	  
	  //If not at the inner end, do nothing more
	  if(this->m_inner_it != this->m_end_it)
	    return *this;

	  //Otherwise, increment the outer iterator
	  do
	    {
	      this->m_outer_it++;
	      this->m_inner_it = this->m_outer_it;
	  
	      //If at the end, do nothing more
	      if(this->m_outer_it == this->m_end_it)
		return *this;

	      //Iterate over inner iterator until unbonded particles are found
	      do
		{
		  this->m_inner_it++;
		}
	      while(this->m_inner_it != this->m_end_it && this->m_C->are_1_2(*this->m_inner_it, *this->m_outer_it));

	    }
	  while(this->m_inner_it == this->m_end_it);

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

      static inline Iterator begin(const CovalentStructure& C);

      static inline Iterator end(const CovalentStructure& C);
      
    };//end class T_Unbonded_particles_visitor


    /**
       \sbl_add_package_main_class{Molecular_potential_energy, T_Unbonded_particles_with_threshold_visitor,      
       Defines iterator over all distinct pairs of particles.,

       \details Defines iterator over all distinct pairs of
       particles. It also implements a threshold over which pairs of
       particles are not considered.

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam ConformationType Representation of a geometric conformation

       }
    */  
    template <class CovalentStructure, class ConformationType>
    class T_Unbonded_particles_with_threshold_visitor
    {
      
    public:
      
      typedef T_Unbonded_particles_with_threshold_visitor<CovalentStructure, ConformationType> Self;
      
      typedef CovalentStructure                                                  Covalent_structure;
      
      typedef ConformationType                                                   Conformation;
      
      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;
      
      typedef typename Conformation_traits::FT FT;

      typedef T_Unbonded_particles_visitor<CovalentStructure>                    Visitor_base;

      typedef typename Visitor_base::Iterator                                    Iterator_base;

      class Is_under_threshold
      {
	
      private:
	
	static FT s_threshold;
	
	static bool s_ignore_angle_bonds;

	static const Conformation* s_C;
	
	const CovalentStructure* m_S;
	
      public:

	static void set_threshold(const FT& threshold)
	{
	  s_threshold = threshold;
	}
	
	static void ignore_angle_bonds(bool b)
	{
	  s_ignore_angle_bonds = b;
	}

	static void set_geometry(const Conformation& C)
	{
	  s_C = &C;
	}

	inline Is_under_threshold(const CovalentStructure& S)
	  : m_S(&S)
	{
	}

	inline Is_under_threshold(void)
	  : m_S(NULL)
	{
	}

	inline Is_under_threshold(const Is_under_threshold& other)
	  : m_S(other.m_S)
	{
	}

	bool are_bonded(typename CovalentStructure::Particle_rep p, typename CovalentStructure::Particle_rep q)const
	{
	  //If p and q are bonded, returns true. Otherwise, return
	  //true iff we have to ignore bond angles and p and q are in
	  //1-3 positions.
	  return this->m_S->are_1_2(p, q) ||
	    (s_ignore_angle_bonds && this->m_S->are_1_3(p, q));
	}
	
	inline bool operator()(const std::pair<typename CovalentStructure::Particle_rep, typename CovalentStructure::Particle_rep>& p)const
	{
	  if(are_bonded(p.first, p.second))
	    return false;
	  
	  if(s_threshold <= 0)
	    return true;
	  
	  FT x = this->m_S->get_x(*s_C, p.first) - this->m_S->get_x(*s_C, p.second);
	  FT y = this->m_S->get_y(*s_C, p.first) - this->m_S->get_y(*s_C, p.second);
	  FT z = this->m_S->get_z(*s_C, p.first) - this->m_S->get_z(*s_C, p.second);

	  return x*x + y*y + z*z < s_threshold;
	}
	
      };
      
      typedef boost::filter_iterator<Is_under_threshold, Iterator_base>          Iterator;
	
    public:

      static inline void set_threshold(const FT& threshold)
      {
	Is_under_threshold::set_threshold(threshold);
      }

      static inline void ignore_bonds_1(bool b)
      {
	Is_under_threshold::ignore_bonds_1(b);
      }

      static inline void ignore_bonds_2(bool b)
      {
	Is_under_threshold::ignore_bonds_2(b);
      }

      static inline void set_geometry(const Conformation& C)
      {
	Is_under_threshold::set_geometry(C);
      }

      static inline Iterator begin(const CovalentStructure& S);

      static inline Iterator end(const CovalentStructure& S);
      
    };//end class T_Unbonded_particles_with_threshold_visitor


    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Bonded_particles_visitor,
       
       Defines iterator over the bonds of a covalent structure.,

       \details Defines iterator over the bonds of a covalent structure.

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       }
    */  
    template <class CovalentStructure>
    class T_Bonded_particles_visitor
    {
      
    public:
      
      typedef T_Bonded_particles_visitor<CovalentStructure> Self;
      typedef CovalentStructure                             Covalent_structure;

      typedef typename CovalentStructure::Bonds_iterator Iterator;

    public:

      static inline Iterator begin(const CovalentStructure& C);

      static inline Iterator end(const CovalentStructure& C);
      
    };//end class T_Bonded_particles_visitor


    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Bond_angles_visitor,
       
       Defines iterator over the bond angles of a covalent structure.,

       \details Defines iterator over the bond angles of a covalent structure.

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       }
    */  
    template <class CovalentStructure>
    class T_Bond_angles_visitor
    {
      
    public:
      
      typedef T_Bond_angles_visitor<CovalentStructure> Self;
      
      typedef CovalentStructure                        Covalent_structure;

      typedef typename CovalentStructure::Bond_angles_iterator Iterator;

    public:

      static inline Iterator begin(const CovalentStructure& C);

      static inline Iterator end(const CovalentStructure& C);
      
    };//end class T_Bond_angles_visitor



    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Dihedral_angles_visitor,
       
       Defines iterator over the dihedral angles of a covalent structure.,

       \details Defines iterator over the dihedral angles of a covalent structure.

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       }
    */  
    template <class CovalentStructure>
    class T_Dihedral_angles_visitor
    {
      
    public:
      
      typedef T_Dihedral_angles_visitor<CovalentStructure> Self;

      typedef CovalentStructure                           Covalent_structure;
      typedef typename CovalentStructure::Dihedral_angles_iterator Iterator;

    public:

      static inline Iterator begin(const CovalentStructure& C);

      static inline Iterator end(const CovalentStructure& C);
      
    };//end class T_Dihedral_angles_visitor

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Improper_angles_visitor,
       
       Defines iterator over the improper angles of a covalent structure.,

       \details Defines iterator over the improper angles of a covalent structure.

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       }
    */  
    template <class CovalentStructure>
    class T_Improper_angles_visitor
    {
      
    public:
      
      typedef T_Improper_angles_visitor<CovalentStructure> Self;

      typedef CovalentStructure                           Covalent_structure;
      typedef typename CovalentStructure::Improper_angles_iterator Iterator;

    public:

      static inline Iterator begin(const CovalentStructure& C);

      static inline Iterator end(const CovalentStructure& C);
      
    };//end class T_Improper_angles_visitor


    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_bond_length_term_harmonic,
       
       Defines the standard term associated to the bond length contribution.,

       \details Defines the standard term associated to the bond length contribution.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as defined in the package \sbl_ref_package{PotentialEnergyParameters}

       }
    */  
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_bond_length_term_harmonic
    {
      
    public:
      
      typedef T_Molecular_potential_energy_bond_length_term_harmonic<ConformationType, CovalentStructure,
							    PotentialEnergyParameters> Self;

      typedef ConformationType                   Conformation;

      typedef PotentialEnergyParameters          Potential_energy_parameters;

      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;

      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;
      
      typedef typename Conformation_traits::FT FT;
      
      typedef typename CovalentStructure::Bond_rep Bond_rep;

      typedef typename PotentialEnergyParameters::Unit_system_traits::Molar_energy_quantity Molar_energy_quantity;
    public:

      inline Molar_energy_quantity operator()(const ConformationType& C, const CovalentStructure& S, const Bond_rep& bond)const;
      
    };//end class T_Molecular_potential_energy_bond_length_term_harmonic


    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_bond_angle_term_harmonic,
       
       Defines the standard term associated to the bond angle contribution.,

       \details Defines the standard term associated to the bond angle contribution.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as defined in the package \sbl_ref_package{PotentialEnergyParameters}

       }
    */  
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_bond_angle_term_harmonic
    {
      
    public:
      
      typedef T_Molecular_potential_energy_bond_angle_term_harmonic<ConformationType, CovalentStructure,
							   PotentialEnergyParameters> Self;

      typedef ConformationType                               Conformation;
      typedef PotentialEnergyParameters          Potential_energy_parameters;

      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;

      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;
      
      typedef typename Conformation_traits::FT FT;
      
      typedef typename CovalentStructure::Bond_angle_rep Bond_angle_rep;

      typedef typename PotentialEnergyParameters::Unit_system_traits::Molar_energy_quantity Molar_energy_quantity;
    public:

      inline Molar_energy_quantity operator()(const ConformationType& C, const CovalentStructure& S, const Bond_angle_rep& angle)const;
      
    };//end class T_Molecular_potential_energy_bond_angle_term_harmonic


    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_bond_angle_term_Urey_Bradley,
       
       Defines the Urey-Bradley term associated to a bond angle.,

       \details For some angles\, in addition to the standard bond
       stretching and angle bending\, this harmonic term account for
       the distance between the first and last particles of an angle.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as defined in the package \sbl_ref_package{PotentialEnergyParameters}

       }
    */  
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_bond_angle_term_Urey_Bradley
    {
      
    public:
      
      typedef T_Molecular_potential_energy_bond_angle_term_Urey_Bradley<ConformationType, CovalentStructure,
							   PotentialEnergyParameters> Self;

      typedef ConformationType                               Conformation;
      typedef PotentialEnergyParameters          Potential_energy_parameters;

      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;

      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;
      
      typedef typename Conformation_traits::FT FT;
      
      typedef typename CovalentStructure::Bond_angle_rep Bond_angle_rep;

      typedef typename PotentialEnergyParameters::Unit_system_traits::Molar_energy_quantity Molar_energy_quantity;
    public:

      inline Molar_energy_quantity operator()(const ConformationType& C, const CovalentStructure& S, const Bond_angle_rep& angle)const;
      
    };//end class T_Molecular_potential_energy_bond_angle_term_Urey_Bradley

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_torsion_angle_term_harmonic,
       
       Defines the harmonic term associated to the proper dihedral angle contribution.,

       \details Defines the harmonic term associated to the proper dihedral angle contribution.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as defined in the package \sbl_ref_package{PotentialEnergyParameters}

       }
    */  
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_torsion_angle_term_harmonic
    {
      
    public:
      
      typedef T_Molecular_potential_energy_torsion_angle_term_harmonic<ConformationType, CovalentStructure,
								       PotentialEnergyParameters> Self;

      typedef ConformationType                   Conformation;

      typedef PotentialEnergyParameters          Potential_energy_parameters;
      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;

      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;
      
      typedef typename Conformation_traits::FT FT;
      
      typedef typename CovalentStructure::Torsion_angle_rep Torsion_angle_rep;
      typedef typename PotentialEnergyParameters::Unit_system_traits::Molar_energy_quantity Molar_energy_quantity;

    public:

      inline Molar_energy_quantity operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle)const;
      
    };//end class T_Molecular_potential_energy_torsion_angle_term_harmonic

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_torsion_angle_term_periodic,
       
       Defines the periodic term associated to the proper dihedral angle contribution.,

       \details Note that if this term is used\, 1-4 LJ special interactions have to be included (i.e interactions between first and fourth particles of a proper dihedral angle).

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as defined in the package \sbl_ref_package{PotentialEnergyParameters}

       }
    */  
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_torsion_angle_term_periodic
    {
      
    public:
      
      typedef T_Molecular_potential_energy_torsion_angle_term_periodic<ConformationType, CovalentStructure,
								       PotentialEnergyParameters> Self;

      typedef ConformationType                   Conformation;

      typedef PotentialEnergyParameters          Potential_energy_parameters;
      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;
      
      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;
      
      typedef typename Conformation_traits::FT FT;
      
      typedef typename CovalentStructure::Torsion_angle_rep Torsion_angle_rep;
      typedef typename PotentialEnergyParameters::Unit_system_traits::Molar_energy_quantity Molar_energy_quantity;

    public:

      inline Molar_energy_quantity operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle)const;
      
    };//end class T_Molecular_potential_energy_torsion_angle_term_periodic

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_torsion_angle_term_Fourier,
       
       Defines the Fourier term associated to the proper dihedral angle contribution.,

       \details Defines the Fourier term associated to the proper dihedral angle contribution.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as defined in the package \sbl_ref_package{PotentialEnergyParameters}

       }
    */  
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_torsion_angle_term_Fourier
    {
      
    public:
      
      typedef T_Molecular_potential_energy_torsion_angle_term_Fourier<ConformationType, CovalentStructure,
								      PotentialEnergyParameters> Self;

      typedef ConformationType                   Conformation;

      typedef PotentialEnergyParameters          Potential_energy_parameters;
      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;
      
      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;
      
      typedef typename Conformation_traits::FT FT;
      
      typedef typename CovalentStructure::Torsion_angle_rep Torsion_angle_rep;
      typedef typename PotentialEnergyParameters::Unit_system_traits::Molar_energy_quantity Molar_energy_quantity;

    public:

      inline Molar_energy_quantity operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle)const;
      
    };//end class T_Molecular_potential_energy_torsion_angle_term_Fourier

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_torsion_angle_term_Ryckaert_Bellemans,
       
       Defines the Ryckaert_Bellemans term associated to the proper dihedral angle contribution. ,

       \details Values for the five coefficients are taken from Gromacs. Note that if this term is used\, 1-4 LJ special interactions are excluded (i.e interactions between first and fourth particles of a proper dihedral angle).

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as defined in the package \sbl_ref_package{PotentialEnergyParameters}

       }
    */  
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_torsion_angle_term_Ryckaert_Bellemans
    {
      
    public:
      
      typedef T_Molecular_potential_energy_torsion_angle_term_Ryckaert_Bellemans<ConformationType, CovalentStructure,
								      PotentialEnergyParameters> Self;

      typedef ConformationType                   Conformation;

      typedef PotentialEnergyParameters          Potential_energy_parameters;
      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;
      
      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;
      
      typedef typename Conformation_traits::FT FT;
      
      typedef typename CovalentStructure::Torsion_angle_rep Torsion_angle_rep;
      typedef typename PotentialEnergyParameters::Unit_system_traits::Molar_energy_quantity Molar_energy_quantity;

    public:

      inline Molar_energy_quantity operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle)const;
      
    };//end class T_Molecular_potential_energy_torsion_angle_term_Ryckaert_Bellemans


    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_cmap_term,
       
       Defines the CMap term associated to a pair of proper dihedral angles. ,

       \details The cmap term is defined for all distinct pairs of
       dihedral angles\, even if in practice\, it is offenly computed
       only for backbones dihedrals.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as defined in the package \sbl_ref_package{PotentialEnergyParameters}

       }
    */  
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_cmap_term
    {
      
    public:
      
      typedef T_Molecular_potential_energy_cmap_term<ConformationType, CovalentStructure,
								      PotentialEnergyParameters> Self;

      typedef ConformationType                   Conformation;

      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;
      
      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;
      
      typedef typename Conformation_traits::FT FT;
      
      typedef typename CovalentStructure::Torsion_angle_rep Torsion_angle_rep;
      typedef typename PotentialEnergyParameters::Unit_system_traits::Molar_energy_quantity Molar_energy_quantity;
      
    public:

      inline Molar_energy_quantity operator()(const ConformationType& C, const CovalentStructure& S, const std::pair<Torsion_angle_rep, Torsion_angle_rep>& angles)const;
      
    };//end class T_Molecular_potential_energy_cmap_term
    
    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_Lennard_Jones_term,
       
       Defines the standard term associated to the Lennard Jones contribution.,

       \details Defines the standard term associated to the Lennard Jones contribution.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as defined in the package \sbl_ref_package{PotentialEnergyParameters}

       }
    */  
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_Lennard_Jones_term
    {
      
    public:
      
      typedef T_Molecular_potential_energy_Lennard_Jones_term<ConformationType, CovalentStructure,
							      PotentialEnergyParameters> Self;

      typedef ConformationType                   Conformation;

      typedef PotentialEnergyParameters          Potential_energy_parameters;
      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;
      
      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;
      
      typedef typename Conformation_traits::FT FT;
      
      typedef typename CovalentStructure::Particle_rep Particle_rep;

      typedef typename PotentialEnergyParameters::Unit_system_traits::Molar_energy_quantity Molar_energy_quantity;
    public:

      inline Molar_energy_quantity operator()(const ConformationType& C, const CovalentStructure& S, const std::pair<Particle_rep, Particle_rep>& p)const;
      
    };//end class T_Molecular_potential_energy_Lennard_Jones_term

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_electrostatic_term,
       
       Defines a standard term associated to the electrostatic contribution.,

       \details Defines a standard term associated to the electrostatic contribution.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as defined in the package sbl_ref_package{PotentialEnergyParameters}

       }
    */  
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_electrostatic_term
    {
      
    public:
      
      typedef T_Molecular_potential_energy_electrostatic_term<ConformationType, CovalentStructure,
							      PotentialEnergyParameters> Self;

      typedef ConformationType                   Conformation;

      typedef PotentialEnergyParameters          Potential_energy_parameters;
      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;
      
      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;
      
      typedef typename Conformation_traits::FT FT;
      
      typedef typename CovalentStructure::Particle_rep Particle_rep;

      typedef typename PotentialEnergyParameters::Unit_system_traits::Molar_energy_quantity Molar_energy_quantity;
    public:

      inline Molar_energy_quantity operator()(const ConformationType& C, const CovalentStructure& S, const std::pair<Particle_rep, Particle_rep>& p)const;
      
    };//end class T_Molecular_potential_energy_electrostatic_term

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_contribution,
       
       Contribution of an energy term to the potential energy function.,

       \details It uses the Visitor for iterating over all interesting
       tuples of particles for computing the term given by Term.

       \tparam Visitor : model of a class defining the Iterator type\, the begin() and end() static methods for iterating over all interesting tuples of particles

       \tparam Term model of functor taking a tuple of particles as input and returning their contribution to the energy function for the given term.

       \tparam Terms With C++11\, it is possible to add different terms using the same visitor through the variadic template feature.

       }
    */  
#ifndef BOOST_NO_CXX11_VARIADIC_TEMPLATES
    template <class Visitor, class Term, typename... Terms>
    class T_Molecular_potential_energy_contribution
    {
      
    public:

      typedef T_Molecular_potential_energy_contribution<Visitor, Term, Terms...> Self;

      typedef typename Term::Conformation                              Conformation;

      typedef typename Visitor::Covalent_structure                     Covalent_structure;

      typedef typename Term::FT                                        FT;
      typedef typename Term::Potential_energy_parameters::Unit_system_traits::Molar_energy_quantity Molar_energy_quantity;
           
    public:

      inline Molar_energy_quantity operator()(const Conformation& C, const Covalent_structure& S)const;
	
    };//end class T_Molecular_potential_energy_contribution
    
    template <class Visitor, class Term>
    class T_Molecular_potential_energy_contribution<Visitor, Term>
    {
      
    public:

      typedef T_Molecular_potential_energy_contribution<Visitor, Term> Self;

      typedef typename Term::Conformation                              Conformation;

      typedef typename Visitor::Covalent_structure                     Covalent_structure;

      typedef typename Term::FT                                        FT;
      typedef typename Term::Potential_energy_parameters::Unit_system_traits::Molar_energy_quantity Molar_energy_quantity;
           
    public:

      inline Molar_energy_quantity operator()(const Conformation& C, const Covalent_structure& S)const;
	
    };//end class T_Molecular_potential_energy_contribution
#else
    template <class Visitor, class Term>
    class T_Molecular_potential_energy_contribution
    {
      
    public:

      typedef T_Molecular_potential_energy_contribution<Visitor, Term> Self;

      typedef typename Term::Conformation                              Conformation;

      typedef typename Visitor::Covalent_structure                     Covalent_structure;

      typedef typename Term::FT                                        FT;
      typedef typename Term::Potential_energy_parameters::Unit_system_traits::Molar_energy_quantity Molar_energy_quantity;
           
    public:

      inline Molar_energy_quantity operator()(const Conformation& C, const Covalent_structure& S)const;
	
    };//end class T_Molecular_potential_energy_contribution

#endif
 
    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_bonded_contribution,
       
       Contribution of all bonded energy terms to the potential energy function.,

       \details It combines the three contributions to the energy
       function related to bonded lengths\, bonded angles and dihedral angles.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as defined in the package \sbl_ref_package{PotentialEnergyParameters}

       \tparam EnergyBondedLengthsTerm model of term from bonded lengths.

       \tparam EnergyBondAnglesTerm model of term from bonded angles.

       \tparam EnergyDihedralAnglesTerm model of term from dihedral angles.
       \tparam EnergyImproperAnglesTerm model of term from improper angles.
       }
    */  
    template <class ConformationType,
	      class CovalentStructure,
	      class PotentialEnergyParameters,
	      class EnergyBondedLengthsTerm = T_Molecular_potential_energy_bond_length_term_harmonic<ConformationType, CovalentStructure, PotentialEnergyParameters>,
	      class EnergyBondAnglesTerm = T_Molecular_potential_energy_bond_angle_term_harmonic<ConformationType, CovalentStructure, PotentialEnergyParameters>,
	      class EnergyDihedralAnglesTerm = T_Molecular_potential_energy_torsion_angle_term_periodic<ConformationType, CovalentStructure, PotentialEnergyParameters>,
	      class EnergyImproperAnglesTerm = T_Molecular_potential_energy_torsion_angle_term_harmonic<ConformationType, CovalentStructure, PotentialEnergyParameters> >
    class T_Molecular_potential_energy_bonded_contribution
    {
      
    public:

      typedef T_Molecular_potential_energy_bonded_contribution<ConformationType,
							       CovalentStructure,
							       PotentialEnergyParameters,
							       EnergyBondedLengthsTerm,
							       EnergyBondAnglesTerm,
							       EnergyDihedralAnglesTerm,
							       EnergyImproperAnglesTerm>     Self;

      typedef typename EnergyBondedLengthsTerm::FT                                          FT;

      typedef ConformationType                                                              Conformation;

      typedef PotentialEnergyParameters          Potential_energy_parameters;
      typedef CovalentStructure                                                             Covalent_structure;

      typedef T_Molecular_potential_energy_contribution<T_Bonded_particles_visitor<CovalentStructure>,
							EnergyBondedLengthsTerm>                        Bond_lengths_contribution;

      typedef T_Molecular_potential_energy_contribution<T_Bond_angles_visitor<CovalentStructure>,
							EnergyBondAnglesTerm>                         Bond_angles_contribution;

      typedef T_Molecular_potential_energy_contribution<T_Dihedral_angles_visitor<CovalentStructure>,
							EnergyDihedralAnglesTerm>                        Dihedral_angles_contribution;

      typedef T_Molecular_potential_energy_contribution<T_Improper_angles_visitor<CovalentStructure>,
							EnergyImproperAnglesTerm>                        Improper_angles_contribution;
                     
      typedef typename PotentialEnergyParameters::Unit_system_traits::Molar_energy_quantity Molar_energy_quantity;             
    private:

      Bond_lengths_contribution m_bond_lengths_contribution;

      Bond_angles_contribution  m_bond_angles_contribution;

      Dihedral_angles_contribution m_dihedral_angles_contribution;

      Improper_angles_contribution m_improper_angles_contribution;
           
    public:

      inline Molar_energy_quantity operator()(const Conformation& C, const Covalent_structure& S)const;

      inline Molar_energy_quantity get_bond_lengths_contribution(const Conformation& C, const Covalent_structure& S)const;

      inline Molar_energy_quantity get_bond_angles_contribution(const Conformation& C, const Covalent_structure& S)const;

      inline Molar_energy_quantity get_dihedral_angles_contribution(const Conformation& C, const Covalent_structure& S)const;

      inline Molar_energy_quantity get_improper_angles_contribution(const Conformation& C, const Covalent_structure& S)const;
	
    };//end class T_Molecular_potential_energy_bonded_contribution
    
   
    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy,
       
       Potential energy function adding up all the input contributions (C++11 only).,

       \details It uses variadic templates for adding up different contributions.

       \tparam Contribution model of a functor taking a conformation and its covalent structure and returning a given energy contribution.

       \tparam Contributions With C++11\, it is possible to add different contributions through the variadic template feature.

       }
    */  
#ifndef BOOST_NO_CXX11_VARIADIC_TEMPLATES
    template <class Contribution, typename... Contributions>
    class T_Molecular_potential_energy
    {
      
    public:

      typedef T_Molecular_potential_energy<Contribution, Contributions...> Self;

      typedef typename Contribution::Conformation                                   Conformation;

      typedef typename Contribution::Covalent_structure                             Covalent_structure;

      typedef typename Contribution::FT                                             FT;
           
    public:

      inline auto operator()(const Conformation& C, const Covalent_structure& S)const;
	
    };//end class T_Molecular_potential_energy
    
    template <class Contribution>
    class T_Molecular_potential_energy<Contribution>
    {
      
    public:

      typedef T_Molecular_potential_energy<Contribution>  Self;

      typedef typename Contribution::Conformation         Conformation;

      typedef typename Contribution::Covalent_structure   Covalent_structure;

      typedef typename Contribution::FT                   FT;
           
    public:

      inline auto operator()(const Conformation& C, const Covalent_structure& S)const;
	
    };//end class T_Molecular_potential_energy
#endif
    
    //Implementation    

#ifndef BOOST_NO_CXX11_VARIADIC_TEMPLATES
    template <class Visitor, class Term, typename... Terms>
    typename T_Molecular_potential_energy_contribution<Visitor, Term, Terms...>::Molar_energy_quantity
    T_Molecular_potential_energy_contribution<Visitor, Term, Terms...>::operator()(const Conformation& C, const Covalent_structure& S)const
    {
      return T_Molecular_potential_energy_contribution<Visitor, Term>()(C, S) + T_Molecular_potential_energy_contribution<Visitor, Terms...>()(C, S);
    }
    template <class Visitor, class Term>
    typename T_Molecular_potential_energy_contribution<Visitor, Term>::Molar_energy_quantity
    T_Molecular_potential_energy_contribution<Visitor, Term>::operator()(const Conformation& C, const Covalent_structure& S)const
    {
      Molar_energy_quantity energy = 0;
      Term term;
      for(typename Visitor::Iterator it = Visitor::begin(S); it != Visitor::end(S); it++)
	{
	  energy += term(C, S, *it);
	}

      return energy;
    }
#else
    template <class Visitor, class Term>
    typename T_Molecular_potential_energy_contribution<Visitor, Term>::Molar_energy_quantity
    T_Molecular_potential_energy_contribution<Visitor, Term>::operator()(const Conformation& C, const Covalent_structure& S)const
    {
      Molar_energy_quantity energy = 0;
      Term term;
      for(typename Visitor::Iterator it = Visitor::begin(S); it != Visitor::end(S); it++)
	energy += term(C, S, *it);

      return energy;
    }
#endif
    
    template <class ConformationType,
	      class CovalentStructure,
	      class PotentialEnergyParameters,
	      class EnergyBondedLengthsTerm,
	      class EnergyBondAnglesTerm,
	      class EnergyDihedralAnglesTerm,
	      class EnergyImproperAnglesTerm>
    typename T_Molecular_potential_energy_bonded_contribution<ConformationType, CovalentStructure, PotentialEnergyParameters, EnergyBondedLengthsTerm, EnergyBondAnglesTerm, EnergyDihedralAnglesTerm, EnergyImproperAnglesTerm>::Molar_energy_quantity
    T_Molecular_potential_energy_bonded_contribution<ConformationType, CovalentStructure, PotentialEnergyParameters, EnergyBondedLengthsTerm, EnergyBondAnglesTerm, EnergyDihedralAnglesTerm, EnergyImproperAnglesTerm>::operator()(const Conformation& C, const Covalent_structure& S)const
    {
      return
	this->get_bond_lengths_contribution(C, S) +
	this->get_bond_angles_contribution(C, S) +
	this->get_dihedral_angles_contribution(C, S) +
	this->get_improper_angles_contribution(C, S);
    }
    
    template <class ConformationType,
	      class CovalentStructure,
	      class PotentialEnergyParameters,
	      class EnergyBondedLengthsTerm,
	      class EnergyBondAnglesTerm,
	      class EnergyDihedralAnglesTerm,
	      class EnergyImproperAnglesTerm>
    typename T_Molecular_potential_energy_bonded_contribution<ConformationType, CovalentStructure, PotentialEnergyParameters, EnergyBondedLengthsTerm, EnergyBondAnglesTerm, EnergyDihedralAnglesTerm, EnergyImproperAnglesTerm>::Molar_energy_quantity
    T_Molecular_potential_energy_bonded_contribution<ConformationType, CovalentStructure, PotentialEnergyParameters, EnergyBondedLengthsTerm, EnergyBondAnglesTerm, EnergyDihedralAnglesTerm, EnergyImproperAnglesTerm>::get_bond_lengths_contribution(const Conformation& C, const Covalent_structure& S)const
    {
      return this->m_bond_lengths_contribution(C, S);
    }

    template <class ConformationType,
	      class CovalentStructure,
	      class PotentialEnergyParameters,
	      class EnergyBondedLengthsTerm,
	      class EnergyBondAnglesTerm,
	      class EnergyDihedralAnglesTerm,
	      class EnergyImproperAnglesTerm>
    typename T_Molecular_potential_energy_bonded_contribution<ConformationType, CovalentStructure, PotentialEnergyParameters, EnergyBondedLengthsTerm, EnergyBondAnglesTerm, EnergyDihedralAnglesTerm, EnergyImproperAnglesTerm>::Molar_energy_quantity
    T_Molecular_potential_energy_bonded_contribution<ConformationType, CovalentStructure, PotentialEnergyParameters, EnergyBondedLengthsTerm, EnergyBondAnglesTerm, EnergyDihedralAnglesTerm, EnergyImproperAnglesTerm>::get_bond_angles_contribution(const Conformation& C, const Covalent_structure& S)const
    {
      return this->m_bond_angles_contribution(C, S);
    }

    template <class ConformationType,
	      class CovalentStructure,
	      class PotentialEnergyParameters,
	      class EnergyBondedLengthsTerm,
	      class EnergyBondAnglesTerm,
	      class EnergyDihedralAnglesTerm,
	      class EnergyImproperAnglesTerm>
    typename T_Molecular_potential_energy_bonded_contribution<ConformationType, CovalentStructure, PotentialEnergyParameters, EnergyBondedLengthsTerm, EnergyBondAnglesTerm, EnergyDihedralAnglesTerm, EnergyImproperAnglesTerm>::Molar_energy_quantity
    T_Molecular_potential_energy_bonded_contribution<ConformationType, CovalentStructure, PotentialEnergyParameters, EnergyBondedLengthsTerm, EnergyBondAnglesTerm, EnergyDihedralAnglesTerm, EnergyImproperAnglesTerm>::get_dihedral_angles_contribution(const Conformation& C, const Covalent_structure& S)const
    {
      return this->m_dihedral_angles_contribution(C, S);
    }

    template <class ConformationType,
	      class CovalentStructure,
	      class PotentialEnergyParameters,
	      class EnergyBondedLengthsTerm,
	      class EnergyBondAnglesTerm,
	      class EnergyDihedralAnglesTerm,
	      class EnergyImproperAnglesTerm>
    typename T_Molecular_potential_energy_bonded_contribution<ConformationType, CovalentStructure, PotentialEnergyParameters, EnergyBondedLengthsTerm, EnergyBondAnglesTerm, EnergyDihedralAnglesTerm, EnergyImproperAnglesTerm>::Molar_energy_quantity
    T_Molecular_potential_energy_bonded_contribution<ConformationType, CovalentStructure, PotentialEnergyParameters, EnergyBondedLengthsTerm, EnergyBondAnglesTerm, EnergyDihedralAnglesTerm, EnergyImproperAnglesTerm>::get_improper_angles_contribution(const Conformation& C, const Covalent_structure& S)const
    {
      return this->m_improper_angles_contribution(C, S);
    }
    
    template <class CovalentStructure>
    typename T_Bonded_particles_visitor<CovalentStructure>::Iterator
    T_Bonded_particles_visitor<CovalentStructure>::begin(const CovalentStructure& C)
    {
      return C.bonds_begin();
    }
    
    template <class CovalentStructure>
    typename T_Bonded_particles_visitor<CovalentStructure>::Iterator
    T_Bonded_particles_visitor<CovalentStructure>::end(const CovalentStructure& C)
    {
      return C.bonds_end();
    }
    
    template <class CovalentStructure>
    typename T_Bond_angles_visitor<CovalentStructure>::Iterator
    T_Bond_angles_visitor<CovalentStructure>::begin(const CovalentStructure& C)
    {
      return C.bond_angles_begin();
    }
    
    template <class CovalentStructure>
    typename T_Bond_angles_visitor<CovalentStructure>::Iterator
    T_Bond_angles_visitor<CovalentStructure>::end(const CovalentStructure& C)
    {
      return C.bond_angles_end();
    }
    
    template <class CovalentStructure>
    typename T_Dihedral_angles_visitor<CovalentStructure>::Iterator
    T_Dihedral_angles_visitor<CovalentStructure>::begin(const CovalentStructure& C)
    {
      return C.dihedral_angles_begin();
    }
    
    template <class CovalentStructure>
    typename T_Dihedral_angles_visitor<CovalentStructure>::Iterator
    T_Dihedral_angles_visitor<CovalentStructure>::end(const CovalentStructure& C)
    {
      return C.dihedral_angles_end();
    }
    
    template <class CovalentStructure>
    typename T_Improper_angles_visitor<CovalentStructure>::Iterator
    T_Improper_angles_visitor<CovalentStructure>::begin(const CovalentStructure& C)
    {
      return C.improper_angles_begin();
    }
    
    template <class CovalentStructure>
    typename T_Improper_angles_visitor<CovalentStructure>::Iterator
    T_Improper_angles_visitor<CovalentStructure>::end(const CovalentStructure& C)
    {
      return C.improper_angles_end();
    }
    
    template <class CovalentStructure>
    typename T_Phi_psi_dihedral_angles_visitor<CovalentStructure>::Iterator
    T_Phi_psi_dihedral_angles_visitor<CovalentStructure>::begin(const CovalentStructure& C)
    {
      return Iterator::make_begin(C);
    }
    
    template <class CovalentStructure>
    typename T_Phi_psi_dihedral_angles_visitor<CovalentStructure>::Iterator
    T_Phi_psi_dihedral_angles_visitor<CovalentStructure>::end(const CovalentStructure& C)
    {
      return Iterator::make_end(C);
    }
    
    template <class CovalentStructure>
    typename T_Unbonded_particles_visitor<CovalentStructure>::Iterator
    T_Unbonded_particles_visitor<CovalentStructure>::begin(const CovalentStructure& C)
    {
      return Iterator::make_begin(C);
    }
    
    template <class CovalentStructure>
    typename T_Unbonded_particles_visitor<CovalentStructure>::Iterator
    T_Unbonded_particles_visitor<CovalentStructure>::end(const CovalentStructure& C)
    {
      return Iterator::make_end(C);
    }
    
    template <class CovalentStructure, class ConformationType>
    typename SBL::Models::T_Conformation_traits<ConformationType>::FT
    T_Unbonded_particles_with_threshold_visitor<CovalentStructure, ConformationType>::Is_under_threshold::s_threshold = 0;
    
    template <class CovalentStructure, class ConformationType>
    bool
    T_Unbonded_particles_with_threshold_visitor<CovalentStructure, ConformationType>::Is_under_threshold::s_ignore_angle_bonds = false;
    
    template <class CovalentStructure, class ConformationType>
    const ConformationType*
    T_Unbonded_particles_with_threshold_visitor<CovalentStructure, ConformationType>::Is_under_threshold::s_C = NULL;

    template <class CovalentStructure, class ConformationType>
    typename T_Unbonded_particles_with_threshold_visitor<CovalentStructure, ConformationType>::Iterator
    T_Unbonded_particles_with_threshold_visitor<CovalentStructure, ConformationType>::begin(const CovalentStructure& S)
    {
      return Iterator(Is_under_threshold(S), Visitor_base::begin(S), Visitor_base::end(S));
    }
    
    template <class CovalentStructure, class ConformationType>
    typename T_Unbonded_particles_with_threshold_visitor<CovalentStructure, ConformationType>::Iterator
    T_Unbonded_particles_with_threshold_visitor<CovalentStructure, ConformationType>::end(const CovalentStructure& S)
    {
      return Iterator(Is_under_threshold(S), Visitor_base::end(S), Visitor_base::end(S));
    }
        
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    typename T_Molecular_potential_energy_bond_length_term_harmonic<ConformationType, CovalentStructure, PotentialEnergyParameters>::Molar_energy_quantity
    T_Molecular_potential_energy_bond_length_term_harmonic<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Bond_rep& bond)const
    {
      std::pair<typename CovalentStructure::Particle_rep, typename CovalentStructure::Particle_rep> p = S.get_particles(bond);
      auto d = (Internal_coordinates().get_distance(C, S, p.first, p.second)*PotentialEnergyParameters::Unit_system_traits::angstroms -
		PotentialEnergyParameters::get_equilibrium_bond_length(S, p.first, p.second));
      Molar_energy_quantity e = 0.5*d*d*PotentialEnergyParameters::get_bond_length_force_constant(S, p.first, p.second);
      
      return e;
    }
    
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    typename T_Molecular_potential_energy_bond_angle_term_harmonic<ConformationType, CovalentStructure, PotentialEnergyParameters>::Molar_energy_quantity
    T_Molecular_potential_energy_bond_angle_term_harmonic<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Bond_angle_rep& angle)const
    {
      auto d = Internal_coordinates().get_bond_angle(C, S, angle)*PotentialEnergyParameters::Unit_system_traits::radians -
	PotentialEnergyParameters::get_equilibrium_bond_angle
	(S,
	 S.get_particle_rep(angle, 0),
	 S.get_particle_rep(angle, 1),
	 S.get_particle_rep(angle, 2));

      Molar_energy_quantity e = 0.5*d*d*PotentialEnergyParameters::get_bond_angle_force_constant
	(S,
	 S.get_particle_rep(angle, 0),
	 S.get_particle_rep(angle, 1),
	 S.get_particle_rep(angle, 2));
      
      return e;
    }
    
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    typename T_Molecular_potential_energy_bond_angle_term_Urey_Bradley<ConformationType, CovalentStructure, PotentialEnergyParameters>::Molar_energy_quantity
    T_Molecular_potential_energy_bond_angle_term_Urey_Bradley<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Bond_angle_rep& angle)const
    {
      auto d = (Internal_coordinates().get_distance(C, S, S.get_particle_rep(angle, 0), S.get_particle_rep(angle, 2))*PotentialEnergyParameters::Unit_system_traits::angstroms -
	      PotentialEnergyParameters::get_equilibrium_Urey_Bradley
	      (S,
	       S.get_particle_rep(angle, 0),
	       S.get_particle_rep(angle, 1),
	       S.get_particle_rep(angle, 2)));

      Molar_energy_quantity e = d*d*PotentialEnergyParameters::get_Urey_Bradley_force_constant
	(S,
	 S.get_particle_rep(angle, 0),
	 S.get_particle_rep(angle, 1),
	 S.get_particle_rep(angle, 2));
      
      return e;
    }
    
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    typename T_Molecular_potential_energy_torsion_angle_term_harmonic<ConformationType, CovalentStructure, PotentialEnergyParameters>::Molar_energy_quantity
    T_Molecular_potential_energy_torsion_angle_term_harmonic<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle)const
    {
      auto phi = Internal_coordinates().get_torsion_angle(C, S, angle)*PotentialEnergyParameters::Unit_system_traits::radians;
      
      auto phi0 = PotentialEnergyParameters::get_equilibrium_improper_angle
	(S,
	 S.get_particle_rep(angle, 0),
    	 S.get_particle_rep(angle, 1),
     	 S.get_particle_rep(angle, 2),
     	 S.get_particle_rep(angle, 3));
      auto k = PotentialEnergyParameters::get_improper_angle_force_constant
	(S,
	 S.get_particle_rep(angle, 0),
    	 S.get_particle_rep(angle, 1),
     	 S.get_particle_rep(angle, 2),
     	 S.get_particle_rep(angle, 3));
      
      auto diff = (phi - phi0);
      auto diff2 = diff*diff;
      Molar_energy_quantity energy = 0.5*k*diff2;
      return energy;
    }
    
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    typename T_Molecular_potential_energy_torsion_angle_term_periodic<ConformationType, CovalentStructure, PotentialEnergyParameters>::Molar_energy_quantity
    T_Molecular_potential_energy_torsion_angle_term_periodic<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle)const
    {
      FT phi = Internal_coordinates().get_torsion_angle(C, S, angle);
      
      //By convention :
      //-- if cis configuration, the angle should be close to 0
      //-- if trans configuration, the angle should be close to PI
      typename Internal_coordinates::Isomerism_type orientation = Internal_coordinates().get_cis_trans_orientation(C, S, angle);
      if(orientation == CGAL::sign(2*CGAL::abs(phi) - CGAL_PI))
	phi = CGAL::sign(phi)*(CGAL_PI - CGAL::abs(phi));

      const std::map<unsigned, typename PotentialEnergyParameters::Unit_system_traits::Angle_quantity>* phi0s = PotentialEnergyParameters::get_equilibrium_torsion_angles
	(S,
	 S.get_particle_rep(angle, 0),
	 S.get_particle_rep(angle, 1),
	 S.get_particle_rep(angle, 2),
	 S.get_particle_rep(angle, 3));

      const std::map<unsigned, Molar_energy_quantity>* ks = PotentialEnergyParameters::get_torsion_angle_force_constants
	(S,
	 S.get_particle_rep(angle, 0),
	 S.get_particle_rep(angle, 1),
	 S.get_particle_rep(angle, 2),
	 S.get_particle_rep(angle, 3));
            
      if(ks == NULL || phi0s == NULL)
	return 0;
      
      Molar_energy_quantity e = 0.*PotentialEnergyParameters::Unit_system_traits::kilojoules/PotentialEnergyParameters::Unit_system_traits::moles;
      
      assert(ks->size() == phi0s->size());
      typename std::map<unsigned, Molar_energy_quantity>::const_iterator jt = ks->begin();
      for(typename std::map<unsigned, typename PotentialEnergyParameters::Unit_system_traits::Angle_quantity>::const_iterator it = phi0s->begin();  it != phi0s->end(); it++,jt++)
	{
	  assert(it->first == jt->first);
	  FT pn = it->first;	  
	  auto phi0 = it->second;
	  auto k = jt->second;	  
	  FT cos = SBL::GT::Trigonometric_interval_kernel::Get_cosine()(pn*phi - PotentialEnergyParameters::Unit_system_traits::value(phi0));
	  e += (1 + cos)*k;
	}
      
      return e;
    }
    
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    typename T_Molecular_potential_energy_torsion_angle_term_Fourier<ConformationType, CovalentStructure, PotentialEnergyParameters>::Molar_energy_quantity
    T_Molecular_potential_energy_torsion_angle_term_Fourier<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle)const
    {
      FT phi = Internal_coordinates().get_torsion_angle(C, S, angle);   
      //By convention :
      //-- if cis configuration, the angle should be close to 0
      //-- if trans configuration, the angle should be close to PI
      CGAL::Sign orientation = Internal_coordinates().get_cis_trans_orientation(C, S, angle);
      if(orientation == CGAL::sign(2*CGAL::abs(phi) - CGAL_PI))
	phi = CGAL::sign(phi)*(CGAL_PI - CGAL::abs(phi));
      
      FT cos1 = SBL::GT::Trigonometric_interval_kernel::Get_cosine()(phi);
      FT cos2 = SBL::GT::Trigonometric_interval_kernel::Get_cosine()(2*phi);
      FT cos3 = SBL::GT::Trigonometric_interval_kernel::Get_cosine()(3*phi);
      FT cos4 = SBL::GT::Trigonometric_interval_kernel::Get_cosine()(4*phi);
      
      auto a = PotentialEnergyParameters::get_dihedral_coefficient(S, S.get_particle_rep(angle, 0), 0);
      auto b = PotentialEnergyParameters::get_dihedral_coefficient(S, S.get_particle_rep(angle, 0), 1);
      auto c = PotentialEnergyParameters::get_dihedral_coefficient(S, S.get_particle_rep(angle, 0), 2);
      auto d = PotentialEnergyParameters::get_dihedral_coefficient(S, S.get_particle_rep(angle, 0), 3);

      return (a*(1 + cos1) + b*(1 - cos2) + c*(1 + cos3) + d*(1 - cos4));
    }
    
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    typename T_Molecular_potential_energy_torsion_angle_term_Ryckaert_Bellemans<ConformationType, CovalentStructure, PotentialEnergyParameters>::Molar_energy_quantity
    T_Molecular_potential_energy_torsion_angle_term_Ryckaert_Bellemans<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle)const
    {   
      FT phi = Internal_coordinates().get_torsion_angle(C, S, angle);
      //By convention :
      //-- if cis configuration, the angle should be close to PI
      //-- if trans configuration, the angle should be close to 0
      CGAL::Sign orientation = Internal_coordinates().get_cis_trans_orientation(C, S, angle);
      if(orientation != CGAL::sign(2*CGAL::abs(phi) - CGAL_PI))
	phi = CGAL::sign(phi)*(CGAL_PI - CGAL::abs(phi));
      
      //Values obtained from Gromacs
      auto u = PotentialEnergyParameters::Unit_system_traits::kilojoules/PotentialEnergyParameters::Unit_system_traits::moles;
      auto C0 = 9.28*u;
      auto C1 = 12.16*u;
      auto C2 = -13.12*u;
      auto C3 = -3.06*u;
      auto C4 = 26.24*u;
      auto C5 = -31.5*u;
      // FT phi = Internal_coordinates().get_torsion_angle(C, S, angle);
      FT cos0 = 1;
      FT cos1 = SBL::GT::Trigonometric_interval_kernel::Get_cosine()(phi - CGAL_PI);
      FT cos2 = cos1*cos1;
      FT cos3 = cos1*cos2;
      FT cos4 = cos2*cos2;
      FT cos5 = cos4*cos1;
      
      return (C0*cos0 + C1*cos1 + C2*cos2 + C3*cos3 + C4*cos4 + C5*cos5);
    }
    
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    typename T_Molecular_potential_energy_cmap_term<ConformationType, CovalentStructure, PotentialEnergyParameters>::Molar_energy_quantity
    T_Molecular_potential_energy_cmap_term<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const std::pair<Torsion_angle_rep, Torsion_angle_rep>& angles)const
    {
      FT phi = Internal_coordinates().get_torsion_angle(C, S, angles.first);
      //By convention :
      //-- if cis configuration, the angle should be close to 0
      //-- if trans configuration, the angle should be close to PI
      CGAL::Sign orientation = Internal_coordinates().get_cis_trans_orientation(C, S, angles.first);
      if(orientation == CGAL::sign(2*CGAL::abs(phi) - CGAL_PI))
	phi = CGAL::sign(phi)*(CGAL_PI - CGAL::abs(phi));
      FT psi = Internal_coordinates().get_torsion_angle(C, S, angles.second);
      //By convention :
      //-- if cis configuration, the angle should be close to 0
      //-- if trans configuration, the angle should be close to PI
      orientation = Internal_coordinates().get_cis_trans_orientation(C, S, angles.second);
      if(orientation == CGAL::sign(2*CGAL::abs(psi) - CGAL_PI))
	psi = CGAL::sign(psi)*(CGAL_PI - CGAL::abs(psi));

      const typename PotentialEnergyParameters::CMap_coefficients_map* grid = PotentialEnergyParameters::get_cmap_coefficients(S,
															       S.get_particle_rep(angles.first, 0),
															       S.get_particle_rep(angles.first, 1),
															       S.get_particle_rep(angles.first, 2),
															       S.get_particle_rep(angles.first, 3),
															       S.get_particle_rep(angles.second, 0),
															       S.get_particle_rep(angles.second, 1),
															       S.get_particle_rep(angles.second, 2),
															       S.get_particle_rep(angles.second, 3));

      if(grid == NULL)
	return 0;


      typename PotentialEnergyParameters::CMap_coefficients_map::const_iterator find_phi_L = grid->lower_bound(phi);
      typename PotentialEnergyParameters::CMap_coefficients_map::mapped_type::const_iterator find_psi_L = find_phi_L->second.lower_bound(psi);
      
      FT phi_L = find_phi_L->first;
      FT psi_L = find_psi_L->first;

      //Builds the 16 coefficients for the bicubic spline interpolation
      std::vector<std::vector<FT> > coeffs(4, std::vector<FT>(4, 0));

      //Starts at the (i-1) cell from the left 
      typename PotentialEnergyParameters::CMap_coefficients_map::const_iterator it_phi = find_phi_L;
      if(it_phi == grid->begin())
	it_phi = grid->end();
      it_phi--;

      
      for(unsigned i = 0; i < 4; i++)
	{
	  
	  //Starts at the (j-1) cell from the bottom
	  typename PotentialEnergyParameters::CMap_coefficients_map::mapped_type::const_iterator it_psi = it_phi->second.lower_bound(psi);
	  if(it_psi == it_phi->second.begin())
	    it_psi = it_phi->second.end();
	  it_psi--;
	  
	  for(unsigned j = 0; j < 4; j++)
	    {
	      coeffs[i][j] = it_psi->second;
	      it_psi++;

	      //If at the end, the grid is cyclic, so just back to the beginning
	      if(it_psi == it_phi->second.end())
		it_psi = it_phi->second.begin();
	    }
	  
	  it_phi++;
	  //If at the end, the grid is cyclic, so just back to the beginning
	  if(it_phi == grid->end())
	    it_phi = grid->begin();
	}
      
      
      unsigned resolution = PotentialEnergyParameters::get_cmap_resolution(S,
									   S.get_particle_rep(angles.first, 0),
									   S.get_particle_rep(angles.first, 1),
									   S.get_particle_rep(angles.first, 2),
									   S.get_particle_rep(angles.first, 3),
									   S.get_particle_rep(angles.second, 0),
									   S.get_particle_rep(angles.second, 1),
									   S.get_particle_rep(angles.second, 2),
									   S.get_particle_rep(angles.second, 3));

      FT delta_phi = 2*CGAL_PI/resolution;
      FT delta_psi = 2*CGAL_PI/resolution;
      
      std::vector<FT> e_phis(4, 1);
      FT e_phi = (phi - phi_L)/delta_phi;
      for(unsigned i = 1; i < 4; i++)
	e_phis[i] = e_phis[i-1]*e_phi;
      
      std::vector<FT> e_psis(4, 1);
      FT e_psi = (psi - psi_L)/delta_psi;
      for(unsigned j = 1; j < 4; j++)
	e_psis[j] = e_psis[j-1]*e_psi;

      
      Molar_energy_quantity e = 0.*PotentialEnergyParameters::Unit_system_traits::kilojoules/PotentialEnergyParameters::Unit_system_traits::moles;
      for(unsigned i = 1; i < 4; i++)
	for(unsigned j = 0; j < 4; j++)
	  e += coeffs[i][j]*e_phis[i]*e_psis[j]*PotentialEnergyParameters::Unit_system_traits::kilojoules/PotentialEnergyParameters::Unit_system_traits::moles;
	        
      return e;
    }
    
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    typename T_Molecular_potential_energy_Lennard_Jones_term<ConformationType, CovalentStructure, PotentialEnergyParameters>::Molar_energy_quantity
    T_Molecular_potential_energy_Lennard_Jones_term<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const std::pair<Particle_rep, Particle_rep>& p)const
    {	
      auto distance2 = Internal_coordinates().get_squared_distance(C, S, p.first, p.second)*PotentialEnergyParameters::Unit_system_traits::angstroms*PotentialEnergyParameters::Unit_system_traits::angstroms;
      auto distance6 = distance2*distance2*distance2;

      Molar_energy_quantity e = PotentialEnergyParameters::get_Lennard_Jones_epsilon_constant(S, p.first, p.second)*
	(PotentialEnergyParameters::get_Lennard_Jones_repulsive_constant(S, p.first, p.second)/distance6 +
	 PotentialEnergyParameters::get_Lennard_Jones_attractive_constant(S, p.first, p.second))/distance6;

      return e;

    }
    
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    typename T_Molecular_potential_energy_electrostatic_term<ConformationType, CovalentStructure, PotentialEnergyParameters>::Molar_energy_quantity
    T_Molecular_potential_energy_electrostatic_term<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const std::pair<Particle_rep, Particle_rep>& p)const
    {
      auto rij = Internal_coordinates().get_distance(C, S, p.first, p.second)*PotentialEnergyParameters::Unit_system_traits::angstroms;
      auto qi  = PotentialEnergyParameters::get_electrostatic_charge(S, p.first);
      auto qj  = PotentialEnergyParameters::get_electrostatic_charge(S, p.second);
      auto eps0  = PotentialEnergyParameters::get_dielectric_constant(S, p.first, p.second);

      Molar_energy_quantity e = qi*qj/(eps0*rij);

      return e;
    }
    
#ifndef BOOST_NO_CXX11_VARIADIC_TEMPLATES
    template <class Contribution, typename... Contributions>
    auto
    T_Molecular_potential_energy<Contribution, Contributions...>::operator()(const Conformation& C, const Covalent_structure& S)const
    {
      return T_Molecular_potential_energy<Contribution>()(C, S) + T_Molecular_potential_energy<Contributions...>()(C, S);
    }
    template <class Contribution>
    auto
    T_Molecular_potential_energy<Contribution>::operator()(const Conformation& C, const Covalent_structure& S)const
    {
      return Contribution()(C, S);
    }
#endif

  }//end namespace CSB

}//end namespace SBL

#endif
