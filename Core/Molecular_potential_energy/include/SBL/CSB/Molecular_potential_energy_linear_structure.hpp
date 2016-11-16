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
#ifndef _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_LINEAR_STRUCTURE_HPP_
#define _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_LINEAR_STRUCTURE_HPP_


/**
   \file Molecular_potential_energy.hpp
   \brief Potential energy calculation of a molecular conformation from a linear covalent structure.
   \author Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

  <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n

   <b>External Dependency list</b> : 

   \li CGAL
*/

#ifndef _BOOST_ITERATOR_FILTER_ITERATOR_HPP_
#define _BOOST_ITERATOR_FILTER_ITERATOR_HPP_
#include <boost/iterator/filter_iterator.hpp>
#endif

#ifndef _BOOST_ITERATOR_TRANSFORM_ITERATOR_HPP_
#define _BOOST_ITERATOR_TRANSFORM_ITERATOR_HPP_
#include <boost/iterator/transform_iterator.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_HPP_
#include <SBL/CSB/Molecular_potential_energy.hpp>
#endif

namespace SBL
{
  namespace CSB
  {

    //List of classes
    template <class CovalentStructure>
    class T_Bonded_particles_in_linear_structure_visitor;
    template <class CovalentStructure>
    class T_Bond_angles_in_linear_structure_visitor;
    template <class CovalentStructure>
    class T_Torsion_angles_in_linear_structure_visitor;
    
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_torsion_angle_in_linear_structure_term;
    
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_linear_structure_bonded_contribution;

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Bonded_particles_in_linear_structure_visitor,
       
       Defines iterator over the bonded particles in a linear covalent structure.,

       \details Defines iterator over the bonded particles in a linear covalent structure.

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       }
    */  
    template <class CovalentStructure>
    class T_Bonded_particles_in_linear_structure_visitor
    {
      
    public:
      
      typedef T_Bonded_particles_in_linear_structure_visitor<CovalentStructure> Self;

      typedef typename CovalentStructure::Bond_rep         Bond_rep;


      typedef typename CovalentStructure::Bonds_iterator   Iterator;

    public:

      static inline Iterator begin(const CovalentStructure& C);

      static inline Iterator end(const CovalentStructure& C);
      
    };//end class T_Bond_angles_in_linear_structure_visitor

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Bond_angles_in_linear_structure_visitor,
       
       Defines iterator over the bonded angles in a linear covalent structure.,

       \details Defines iterator over the bonded angles in a linear covalent structure.

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       }
    */  
    template <class CovalentStructure>
    class T_Bond_angles_in_linear_structure_visitor
    {
      
    public:
      
      typedef T_Bond_angles_in_linear_structure_visitor<CovalentStructure> Self;

      typedef typename CovalentStructure::Bond_rep       Bond_rep;

      typedef typename CovalentStructure::Bond_angle_rep Bond_angle_rep;

      class Get_bond_angle_from_bond
      {
      private:
	const CovalentStructure* m_C;
      public:
	typedef Bond_angle_rep result_type;
	inline Get_bond_angle_from_bond(const CovalentStructure* C = NULL) : m_C(C) {}
	inline Bond_angle_rep operator()(const Bond_rep& bond)const
	{
	  Bond_angle_rep angle;
	  for(typename CovalentStructure::Incident_bonds_iterator it = this->m_C->incident_bonds_begin(this->m_C->get_particles(bond).second);
	      it != this->m_C->incident_bonds_end(this->m_C->get_particles(bond).second); it++)
	    {
	      std::pair<bool, Bond_angle_rep> b = this->m_C->get_bond_angle_rep(bond, *it);
	      if(b.first)
		return b.second;
	      
	    }
	  assert(false);
	  return angle;
	}
      };//end class Get_bond_angle_from_bond

      class Is_bond_angle
      {
      private:
	const CovalentStructure* m_C;
      public:
	inline Is_bond_angle(const CovalentStructure* C = NULL) : m_C(C) {}
	inline bool operator()(const Bond_rep& bond)const
	{
	  return
	    this->m_C->get_particles(bond).first + 2 < this->m_C->get_number_of_particles() ||
	    this->m_C->get_particles(bond).second + 2 < this->m_C->get_number_of_particles();
	}
      };//end class Is_bond_angle
      
      typedef boost::filter_iterator
      <Is_bond_angle, typename CovalentStructure::Bonds_iterator>  Filtered_bonds_iterator;
      
      typedef boost::transform_iterator
      <Get_bond_angle_from_bond, Filtered_bonds_iterator>                   Iterator;

    public:

      static inline Iterator begin(const CovalentStructure& C);

      static inline Iterator end(const CovalentStructure& C);
      
    };//end class T_Bond_angles_in_linear_structure_visitor


    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Torsion_angles_in_linear_structure_visitor,
       
       Defines iterator over the torsion angles in a linear covalent structure.,

       \details Defines iterator over the torsion angles in a linear covalent structure.

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       }
    */  
    template <class CovalentStructure>
    class T_Torsion_angles_in_linear_structure_visitor
    {
      
    public:
      
      typedef T_Torsion_angles_in_linear_structure_visitor<CovalentStructure> Self;

      typedef typename CovalentStructure::Bond_rep          Bond_rep;

      typedef typename CovalentStructure::Torsion_angle_rep Torsion_angle_rep;

      class Get_torsion_angle_from_bond
      {
      private:
	const CovalentStructure* m_C;
      public:
	typedef Torsion_angle_rep result_type;
	inline Get_torsion_angle_from_bond(const CovalentStructure* C = NULL) : m_C(C) {}
	inline Torsion_angle_rep operator()(const Bond_rep& bond)const
	{
	  Torsion_angle_rep angle;
	  for(typename CovalentStructure::Incident_bonds_iterator it = this->m_C->incident_bonds_begin(this->m_C->get_particles(bond).second);
	      it != this->m_C->incident_bonds_end(this->m_C->get_particles(bond).second); it++)
	    for(typename CovalentStructure::Incident_bonds_iterator jt = this->m_C->incident_bonds_begin(this->m_C->get_particles(*it).second);
		jt != this->m_C->incident_bonds_end(this->m_C->get_particles(*it).second); jt++)
	      {
		std::pair<bool, Torsion_angle_rep> b = this->m_C->get_torsion_angle_rep(bond, *it, *jt);
		if(b.first)
		  return b.second;
	      }
	  assert(false);
	  return angle;
	}
      };//end class Get_torsion_angle_from_bond

      class Is_torsion_angle
      {
      private:
	const CovalentStructure* m_C;
      public:
	inline Is_torsion_angle(const CovalentStructure* C = NULL) : m_C(C) {}
	inline bool operator()(const Bond_rep& bond)const
	{
	  return
	    this->m_C->get_particles(bond).first + 3 < this->m_C->get_number_of_particles() ||
	    this->m_C->get_particles(bond).second + 3 < this->m_C->get_number_of_particles();
	}
      };//end class Is_torsion_angle
      
      typedef boost::filter_iterator
      <Is_torsion_angle, typename CovalentStructure::Bonds_iterator>  Filtered_bonds_iterator;
      
      typedef boost::transform_iterator
      <Get_torsion_angle_from_bond, Filtered_bonds_iterator>                   Iterator;

    public:

      static inline Iterator begin(const CovalentStructure& C);

      static inline Iterator end(const CovalentStructure& C);
      
    };//end class T_Torsion_angles_in_linear_structure_visitor
    
    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_torsion_angle_in_linear_structure_term,
       
       Defines the term associated to the torsion angle contribution in a linear structure.,

       \details It uses knowledge on the secondary structure to infer this term.

       \tparam ConformationType Type of the input geometric conformation as defined in the package \sbl_ref_package{ConformationTraitse}

       \tparam CovalentStructure Type of the input covalent structure as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as defined in the package \sbl_ref_package{PotentialEnergyParameters}

       }
    */  
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_torsion_angle_in_linear_structure_term
    {
      
    public:
      
      typedef T_Molecular_potential_energy_torsion_angle_in_linear_structure_term<ConformationType, CovalentStructure,
										  PotentialEnergyParameters> Self;

      typedef ConformationType                   Conformation;

      typedef T_Molecular_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;

      typedef typename ConformationType::FT FT;
      
      typedef typename CovalentStructure::Torsion_angle_rep Torsion_angle_rep;

    public:

      inline FT operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle)const;
      
    };//end class T_Molecular_potential_energy_torsion_angle_in_linear_structure_term

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_bonded_contribution,
       
       Contribution of all bonded energy terms to the potential energy function.,

       \details It combines the three contributions to the energy
       function related to bonded lengths\, bonded angles and torsion
       angles.

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}.

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as defined in the package \sbl_ref_package{PotentialEnergyParameters}

       }
    */  
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_linear_structure_bonded_contribution :
      public T_Molecular_potential_energy_bonded_contribution<ConformationType, CovalentStructure, PotentialEnergyParameters,
							      T_Molecular_potential_energy_bond_length_term<ConformationType, CovalentStructure, PotentialEnergyParameters>,
							      T_Molecular_potential_energy_bond_angle_term<ConformationType, CovalentStructure, PotentialEnergyParameters>,
							      T_Molecular_potential_energy_torsion_angle_in_linear_structure_term<ConformationType, CovalentStructure, PotentialEnergyParameters>
							      >
    {
      
    };//end class T_Molecular_potential_energy_linear_structure_bonded_contribution
    
    //Implementation    
    
    template <class CovalentStructure>
    typename T_Bonded_particles_in_linear_structure_visitor<CovalentStructure>::Iterator
    T_Bonded_particles_in_linear_structure_visitor<CovalentStructure>::begin(const CovalentStructure& C)
    {
      return C.bonds_begin();
    };
    
    template <class CovalentStructure>
    typename T_Bonded_particles_in_linear_structure_visitor<CovalentStructure>::Iterator
    T_Bonded_particles_in_linear_structure_visitor<CovalentStructure>::end(const CovalentStructure& C)
    {
      return C.bonds_end();
    };
    
    template <class CovalentStructure>
    typename T_Bond_angles_in_linear_structure_visitor<CovalentStructure>::Iterator
    T_Bond_angles_in_linear_structure_visitor<CovalentStructure>::begin(const CovalentStructure& C)
    {
      Filtered_bonds_iterator it(Is_bond_angle(&C), C.bonds_begin(), C.bonds_end());
      return Iterator(it, Get_bond_angle_from_bond(&C));
    };
    
    template <class CovalentStructure>
    typename T_Bond_angles_in_linear_structure_visitor<CovalentStructure>::Iterator
    T_Bond_angles_in_linear_structure_visitor<CovalentStructure>::end(const CovalentStructure& C)
    {
      Filtered_bonds_iterator it(Is_bond_angle(&C), C.bonds_end(), C.bonds_end());
      return Iterator(it, Get_bond_angle_from_bond(&C));
    };
    
    template <class CovalentStructure>
    typename T_Torsion_angles_in_linear_structure_visitor<CovalentStructure>::Iterator
    T_Torsion_angles_in_linear_structure_visitor<CovalentStructure>::begin(const CovalentStructure& C)
    {
      Filtered_bonds_iterator it(Is_torsion_angle(&C), C.bonds_begin(), C.bonds_end());
      return Iterator(it, Get_torsion_angle_from_bond(&C));
    };
    
    template <class CovalentStructure>
    typename T_Torsion_angles_in_linear_structure_visitor<CovalentStructure>::Iterator
    T_Torsion_angles_in_linear_structure_visitor<CovalentStructure>::end(const CovalentStructure& C)
    {
      Filtered_bonds_iterator it(Is_torsion_angle(&C), C.bonds_end(), C.bonds_end());
      return Iterator(it, Get_torsion_angle_from_bond(&C));
    };
    
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    typename T_Molecular_potential_energy_torsion_angle_in_linear_structure_term<ConformationType, CovalentStructure, PotentialEnergyParameters>::FT
    T_Molecular_potential_energy_torsion_angle_in_linear_structure_term<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle)const
    {
      FT a = PotentialEnergyParameters::get_dihedral_coefficient(S, S.get_particle_rep(angle, 0), 0);
      FT b = PotentialEnergyParameters::get_dihedral_coefficient(S, S.get_particle_rep(angle, 0), 1);
      FT c = PotentialEnergyParameters::get_dihedral_coefficient(S, S.get_particle_rep(angle, 0), 2);
      FT d = PotentialEnergyParameters::get_dihedral_coefficient(S, S.get_particle_rep(angle, 0), 3);

      FT cosine2 = Internal_coordinates().get_signed_squared_cosine_of_torsion_angle(C, S, angle);
      FT cosine  = CGAL::sqrt(CGAL::abs(cosine2))*CGAL::sign(cosine2);
      FT sine    = CGAL::sqrt(CGAL::abs(1 - cosine2))*CGAL::sign(cosine2);
      return a*(1 + cosine) + b*(1 - cosine) + c*(1 + cosine*(4*CGAL::abs(cosine2) - 3) + d/CGAL::sqrt(2.)*(cosine + sine));
    }

  }//end namespace CSB

}//end namespace SBL

#endif
