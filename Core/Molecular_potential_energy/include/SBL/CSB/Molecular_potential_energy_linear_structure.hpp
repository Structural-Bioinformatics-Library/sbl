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
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_torsion_angle_in_linear_structure_term;
    
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_linear_structure_bonded_contribution;
    
    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_torsion_angle_in_linear_structure_term,
       
       Defines the term associated to the torsion angle contribution in a linear structure.,

       \details It uses knowledge on the secondary structure to infer this term.

       \tparam ConformationType Type of the input geometric conformation as defined in the package \sbl_ref_package{ConformationTraits}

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

      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;
      
      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;
      
      typedef typename Conformation_traits::FT FT;
      
      typedef typename CovalentStructure::Torsion_angle_rep Torsion_angle_rep;

      typedef PotentialEnergyParameters Potential_energy_parameters;

      typedef typename PotentialEnergyParameters::Unit_system_traits::Molar_energy_quantity Molar_energy_quantity;

    public:

      inline Molar_energy_quantity operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle)const;
      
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
							      T_Molecular_potential_energy_bond_length_term_harmonic<ConformationType, CovalentStructure, PotentialEnergyParameters>,
							      T_Molecular_potential_energy_bond_angle_term_harmonic<ConformationType, CovalentStructure, PotentialEnergyParameters>,
							      T_Molecular_potential_energy_torsion_angle_in_linear_structure_term<ConformationType, CovalentStructure, PotentialEnergyParameters>
							      >
    {
      
    };//end class T_Molecular_potential_energy_linear_structure_bonded_contribution
    
    //Implementation    
    
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    typename T_Molecular_potential_energy_torsion_angle_in_linear_structure_term<ConformationType, CovalentStructure, PotentialEnergyParameters>::Molar_energy_quantity
    T_Molecular_potential_energy_torsion_angle_in_linear_structure_term<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle)const
    {
      Molar_energy_quantity a = PotentialEnergyParameters::get_dihedral_coefficient(S, S.get_particle_rep(angle, 0), 0);
      Molar_energy_quantity b = PotentialEnergyParameters::get_dihedral_coefficient(S, S.get_particle_rep(angle, 0), 1);
      Molar_energy_quantity c = PotentialEnergyParameters::get_dihedral_coefficient(S, S.get_particle_rep(angle, 0), 2);
      Molar_energy_quantity d = PotentialEnergyParameters::get_dihedral_coefficient(S, S.get_particle_rep(angle, 0), 3);

      FT cosine2 = Internal_coordinates().get_signed_squared_cosine_of_torsion_angle(C, S, angle);
      FT cosine  = CGAL::sqrt(CGAL::abs(cosine2))*CGAL::sign(cosine2);
      FT sine    = CGAL::sqrt(1 - CGAL::abs(cosine2))*CGAL::sign(cosine2);
      return (1. + cosine)*a + (1. - cosine)*b + (1. + cosine*(4.*CGAL::abs(cosine2) - 3.))*c + 1./CGAL::sqrt(2.)*(cosine + sine)*d;
    }

  }//end namespace CSB

}//end namespace SBL

#endif
