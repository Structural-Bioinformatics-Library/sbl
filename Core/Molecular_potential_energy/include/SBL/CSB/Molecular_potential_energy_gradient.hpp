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
#ifndef _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_GRADIENT_HPP_
#define _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_GRADIENT_HPP_


/**
   \file Molecular_potential_energy_gradient.hpp
   \brief Gradient functors based on molecular potential energy functions defined in Molecular_potential_energy.hpp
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

#ifndef _BOOST_ITERATOR_FILTER_ITERATOR_HPP_
#define _BOOST_ITERATOR_FILTER_ITERATOR_HPP_
#include <boost/iterator/filter_iterator.hpp>
#endif

#ifndef _SBL_MODELS_CONFORMATION_TRAITS_HPP_
#include <SBL/Models/Conformation_traits.hpp>
#endif

namespace SBL
{
  namespace CSB
  {

    //List of classes
    template <class ConformationType, class CovalentStructure>
    class T_Molecular_covalent_structure_bond_length_gradient;
    template <class ConformationType, class CovalentStructure>
    class T_Molecular_covalent_structure_bond_angle_gradient;
    template <class ConformationType, class CovalentStructure>
    class T_Molecular_covalent_structure_torsion_angle_gradient;

    //List of classes
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_bond_length_gradient_harmonic;
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_bond_angle_gradient_harmonic;
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_bond_angle_gradient_Urey_Bradley;
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_torsion_angle_gradient_harmonic;
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_torsion_angle_gradient_periodic;
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_torsion_angle_gradient_Fourier;
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_torsion_angle_gradient_Ryckaert_Bellemans;
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_torsion_angle_gradient_in_linear_structure;
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_Lennard_Jones_gradient;
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_electrostatic_gradient;

#ifndef BOOST_NO_CXX11_VARIADIC_TEMPLATES
    template <class Visitor, class Term, typename... Terms>
    class T_Molecular_potential_energy_gradient_contribution;
    template <class Contribution, typename... Contributions>
    class T_Molecular_potential_energy_gradient;
#endif
    template <class MolecularPotentialEnergy, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_numerical_gradient;

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_covalent_structure_bond_length_gradient,
       Defines the gradient associated to the bond length.,

       \details Defines the gradient associated to the bond length.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}
       }
    */  
    template <class ConformationType, class CovalentStructure>
    class T_Molecular_covalent_structure_bond_length_gradient
    {
      
    public:
      
      typedef T_Molecular_covalent_structure_bond_length_gradient
      <ConformationType, CovalentStructure>                        Self;

      typedef ConformationType                                     Conformation;
      
      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;
      
      typedef typename Conformation_traits::FT FT;
      
      typedef typename CovalentStructure::Particle_rep             Particle_rep;
      
      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;
      
    public:

      inline FT* operator()(const ConformationType& C, const CovalentStructure& S, Particle_rep p, Particle_rep q)const;

    };//end class T_Molecular_covalent_structure_bond_length_gradient

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_covalent_structure_bond_angle_gradient,
       
       Defines the gradient associated to the bond angle.,

       \details Defines the gradient associated to the bond angle.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}
       }
    */  
    template <class ConformationType, class CovalentStructure>
    class T_Molecular_covalent_structure_bond_angle_gradient
    {
      
    public:
      
      typedef T_Molecular_covalent_structure_bond_angle_gradient
      <ConformationType, CovalentStructure>                        Self;

      typedef ConformationType                                     Conformation;
      
      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;
      
      typedef typename Conformation_traits::FT FT;
      
      typedef typename CovalentStructure::Bond_angle_rep           Bond_angle_rep;

      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;

    public:

      inline FT* operator()(const ConformationType& C, const CovalentStructure& S, const Bond_angle_rep& angle)const;

    };//end class T_Molecular_covalent_structure_bond_angle_gradient

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_covalent_structure_torsion_angle_gradient,
       
       Defines the gradient associated to the torsion angle.,

       \details Defines the gradient associated to the torsion angle.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}
       }
    */  
    template <class ConformationType, class CovalentStructure>
    class T_Molecular_covalent_structure_torsion_angle_gradient
    {
      
    public:
      
      typedef T_Molecular_covalent_structure_torsion_angle_gradient
      <ConformationType, CovalentStructure>                        Self;

      typedef ConformationType                                     Conformation;
      
      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;
      
      typedef typename Conformation_traits::FT FT;
      
      typedef typename CovalentStructure::Torsion_angle_rep           Torsion_angle_rep;

      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;

    public:

      inline FT* operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle)const;

    };//end class T_Molecular_covalent_structure_torsion_angle_gradient

    
    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_bond_length_gradient_harmonic,
       
       Defines the standard gradient associated to the bond length contribution.,

       \details Defines the standard gradient associated to the bond length contribution.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as defined in the package \sbl_ref_package{PotentialEnergyParameters}

       }
    */  
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_bond_length_gradient_harmonic
    {
      
    public:
      
      typedef T_Molecular_potential_energy_bond_length_gradient_harmonic<ConformationType, CovalentStructure,
							    PotentialEnergyParameters> Self;

      typedef ConformationType                   Conformation;

      typedef PotentialEnergyParameters          Potential_energy_parameters;

      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;
      
      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;
      
      typedef typename Conformation_traits::FT FT;
      
      typedef typename CovalentStructure::Bond_rep Bond_rep;
      
      typedef typename PotentialEnergyParameters::Unit_system_traits Unit_system_traits;

      typedef typename Unit_system_traits::Molar_energy_gradient_quantity Molar_energy_gradient_quantity;

    public:

      inline void operator()(const ConformationType& C, const CovalentStructure& S, const Bond_rep& bond, std::vector<Molar_energy_gradient_quantity>& gradient)const;
      
    };//end class T_Molecular_potential_energy_bond_length_gradient_harmonic


    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_bond_angle_gradient_harmonic,
       
       Defines the standard gradient associated to the bond angle contribution.,

       \details Defines the standard gradient associated to the bond angle contribution.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as defined in the package \sbl_ref_package{PotentialEnergyParameters}

       }
    */  
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_bond_angle_gradient_harmonic
    {
      
    public:
      
      typedef T_Molecular_potential_energy_bond_angle_gradient_harmonic<ConformationType, CovalentStructure,
							   PotentialEnergyParameters> Self;

      typedef ConformationType                               Conformation;
      typedef PotentialEnergyParameters          Potential_energy_parameters;

      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;
      
      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;
      
      typedef typename Conformation_traits::FT FT;
      
      typedef typename CovalentStructure::Bond_angle_rep Bond_angle_rep;
      
      typedef typename PotentialEnergyParameters::Unit_system_traits Unit_system_traits;
      
      typedef typename Unit_system_traits::Molar_energy_gradient_quantity Molar_energy_gradient_quantity;

    public:

      inline void operator()(const ConformationType& C, const CovalentStructure& S, const Bond_angle_rep& angle, std::vector<Molar_energy_gradient_quantity>& gradient)const;
      
    };//end class T_Molecular_potential_energy_bond_angle_gradient_harmonic


    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_bond_angle_gradient_Urey_Bradley,
       
       Defines the Urey-Bradley gradient associated to a bond angle.,

       \details For some angles\, in addition to the standard bond
       stretching and angle bending\, this harmonic gradient account for
       the distance between the first and last particles of an angle.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as defined in the package \sbl_ref_package{PotentialEnergyParameters}

       }
    */  
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_bond_angle_gradient_Urey_Bradley
    {
      
    public:
      
      typedef T_Molecular_potential_energy_bond_angle_gradient_Urey_Bradley<ConformationType, CovalentStructure,
							   PotentialEnergyParameters> Self;

      typedef ConformationType                               Conformation;
      typedef PotentialEnergyParameters          Potential_energy_parameters;

      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;
      
      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;
      
      typedef typename Conformation_traits::FT FT;
      
      typedef typename CovalentStructure::Bond_angle_rep Bond_angle_rep;
      
      typedef typename PotentialEnergyParameters::Unit_system_traits Unit_system_traits;
      
      typedef typename Unit_system_traits::Molar_energy_gradient_quantity Molar_energy_gradient_quantity;

    public:

      inline void operator()(const ConformationType& C, const CovalentStructure& S, const Bond_angle_rep& angle, std::vector<Molar_energy_gradient_quantity>& gradient)const;
      
    };//end class T_Molecular_potential_energy_bond_angle_gradient_Urey_Bradley

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_torsion_angle_gradient_harmonic,
       
       Defines the harmonic gradient associated to the proper dihedral angle contribution.,

       \details Defines the harmonic gradient associated to the proper dihedral angle contribution.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as defined in the package \sbl_ref_package{PotentialEnergyParameters}

       }
    */  
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_torsion_angle_gradient_harmonic
    {
      
    public:
      
      typedef T_Molecular_potential_energy_torsion_angle_gradient_harmonic<ConformationType, CovalentStructure,
								       PotentialEnergyParameters> Self;

      typedef ConformationType                   Conformation;

      typedef PotentialEnergyParameters          Potential_energy_parameters;
      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;
      
      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;
      
      typedef typename Conformation_traits::FT FT;
      
      typedef typename CovalentStructure::Torsion_angle_rep Torsion_angle_rep;
      
      typedef typename PotentialEnergyParameters::Unit_system_traits Unit_system_traits;
      
      typedef typename Unit_system_traits::Molar_energy_gradient_quantity Molar_energy_gradient_quantity;

    public:

      inline void operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle, std::vector<Molar_energy_gradient_quantity>& gradient)const;
      
    };//end class T_Molecular_potential_energy_torsion_angle_gradient_harmonic

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_torsion_angle_gradient_periodic,
       
       Defines the periodic gradient associated to the proper dihedral angle contribution.,

       \details Note that if this gradient is used\, 1-4 LJ special interactions have to be included (i.e interactions between first and fourth particles of a proper dihedral angle).

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as defined in the package \sbl_ref_package{PotentialEnergyParameters}

       }
    */  
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_torsion_angle_gradient_periodic
    {
      
    public:
      
      typedef T_Molecular_potential_energy_torsion_angle_gradient_periodic<ConformationType, CovalentStructure,
								       PotentialEnergyParameters> Self;

      typedef ConformationType                   Conformation;

      typedef PotentialEnergyParameters          Potential_energy_parameters;
      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;
      
      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;
      
      typedef typename Conformation_traits::FT FT;
      
      typedef typename CovalentStructure::Torsion_angle_rep Torsion_angle_rep;
      
      typedef typename PotentialEnergyParameters::Unit_system_traits Unit_system_traits;

      typedef typename Unit_system_traits::Molar_energy_gradient_quantity Molar_energy_gradient_quantity;

      typedef typename Unit_system_traits::Molar_energy_quantity Molar_energy_quantity;

    public:

      inline void operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle, std::vector<Molar_energy_gradient_quantity>& gradient)const;
      
    };//end class T_Molecular_potential_energy_torsion_angle_gradient_periodic

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_torsion_angle_gradient_Fourier,
       
       Defines the Fourier gradient associated to the proper dihedral angle contribution.,

       \details Defines the Fourier gradient associated to the proper dihedral angle contribution.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as defined in the package \sbl_ref_package{PotentialEnergyParameters}

       }
    */  
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_torsion_angle_gradient_Fourier
    {
      
    public:
      
      typedef T_Molecular_potential_energy_torsion_angle_gradient_Fourier<ConformationType, CovalentStructure,
								      PotentialEnergyParameters> Self;

      typedef ConformationType                   Conformation;

      typedef PotentialEnergyParameters          Potential_energy_parameters;
      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;
      
      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;
      
      typedef typename Conformation_traits::FT FT;
      
      typedef typename CovalentStructure::Torsion_angle_rep Torsion_angle_rep;
      
      typedef typename PotentialEnergyParameters::Unit_system_traits Unit_system_traits;

      typedef typename Unit_system_traits::Molar_energy_gradient_quantity Molar_energy_gradient_quantity;

    public:

      inline void operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle, std::vector<Molar_energy_gradient_quantity>& gradient)const;
      
    };//end class T_Molecular_potential_energy_torsion_angle_gradient_Fourier

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_torsion_angle_gradient_Ryckaert_Bellemans,
       
       Defines the Ryckaert_Bellemans gradient associated to the proper dihedral angle contribution. ,

       \details Values for the five coefficients are taken from Gromacs. Note that if this gradient is used\, 1-4 LJ special interactions are excluded (i.e interactions between first and fourth particles of a proper dihedral angle).

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as defined in the package \sbl_ref_package{PotentialEnergyParameters}

       }
    */  
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_torsion_angle_gradient_Ryckaert_Bellemans
    {
      
    public:
      
      typedef T_Molecular_potential_energy_torsion_angle_gradient_Ryckaert_Bellemans<ConformationType, CovalentStructure,
								      PotentialEnergyParameters> Self;

      typedef ConformationType                   Conformation;

      typedef PotentialEnergyParameters          Potential_energy_parameters;
      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;
      
      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;
      
      typedef typename Conformation_traits::FT FT;
      
      typedef typename CovalentStructure::Torsion_angle_rep Torsion_angle_rep;
      
      typedef typename PotentialEnergyParameters::Unit_system_traits Unit_system_traits;
      
      typedef typename Unit_system_traits::Molar_energy_gradient_quantity Molar_energy_gradient_quantity;

    public:

      inline void operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle, std::vector<Molar_energy_gradient_quantity>& gradient)const;
      
    };//end class T_Molecular_potential_energy_torsion_angle_gradient_Ryckaert_Bellemans


    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_torsion_angle_gradient_in_linear_structure,
       
       Defines the gradient associated to the torsion angle contribution in a linear structure.,

       \details It uses knowledge on the secondary structure to infer this term.

       \tparam ConformationType Type of the input geometric conformation as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure Type of the input covalent structure as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as defined in the package \sbl_ref_package{PotentialEnergyParameters}

       }
    */  
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_torsion_angle_gradient_in_linear_structure
    {
      
    public:
      
      typedef T_Molecular_potential_energy_torsion_angle_gradient_in_linear_structure<ConformationType, CovalentStructure,
										  PotentialEnergyParameters> Self;

      typedef ConformationType                   Conformation;

      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;
      
      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;
      
      typedef typename Conformation_traits::FT FT;
      
      typedef typename CovalentStructure::Torsion_angle_rep Torsion_angle_rep;

      typedef PotentialEnergyParameters Potential_energy_parameters;
      
      typedef typename PotentialEnergyParameters::Unit_system_traits Unit_system_traits;
      
      typedef typename Unit_system_traits::Molar_energy_quantity Molar_energy_quantity;
      
      typedef typename Unit_system_traits::Molar_energy_gradient_quantity Molar_energy_gradient_quantity;

    public:

      inline void operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle, std::vector<Molar_energy_gradient_quantity>& gradient)const;
      
    };//end class T_Molecular_potential_energy_torsion_angle_gradient_in_linear_structure
    
    
    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_Lennard_Jones_gradient,
       
       Defines the standard gradient associated to the Lennard Jones contribution.,

       \details Defines the standard gradient associated to the Lennard Jones contribution.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as defined in the package \sbl_ref_package{PotentialEnergyParameters}

       }
    */  
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_Lennard_Jones_gradient
    {
      
    public:
      
      typedef T_Molecular_potential_energy_Lennard_Jones_gradient<ConformationType, CovalentStructure,
							      PotentialEnergyParameters> Self;

      typedef ConformationType                   Conformation;

      typedef PotentialEnergyParameters          Potential_energy_parameters;
      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;
      
      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;
      
      typedef typename Conformation_traits::FT FT;
      
      typedef typename CovalentStructure::Particle_rep Particle_rep;
      
      typedef typename PotentialEnergyParameters::Unit_system_traits Unit_system_traits;
      
      typedef typename Unit_system_traits::Molar_energy_gradient_quantity Molar_energy_gradient_quantity;

    public:

      inline void operator()(const ConformationType& C, const CovalentStructure& S, const std::pair<Particle_rep, Particle_rep>& p, std::vector<Molar_energy_gradient_quantity>& gradient)const;
      
    };//end class T_Molecular_potential_energy_Lennard_Jones_gradient

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_electrostatic_gradient,
       
       Defines a standard gradient associated to the electrostatic contribution.,

       \details Defines a standard gradient associated to the electrostatic contribution.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as defined in the package sbl_ref_package{PotentialEnergyParameters}

       }
    */  
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_electrostatic_gradient
    {
      
    public:
      
      typedef T_Molecular_potential_energy_electrostatic_gradient<ConformationType, CovalentStructure,
							      PotentialEnergyParameters> Self;

      typedef ConformationType                   Conformation;

      typedef PotentialEnergyParameters          Potential_energy_parameters;
      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;
      
      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;
      
      typedef typename Conformation_traits::FT FT;
      
      typedef typename CovalentStructure::Particle_rep Particle_rep;
      
      typedef typename PotentialEnergyParameters::Unit_system_traits Unit_system_traits;

      typedef typename Unit_system_traits::Molar_energy_gradient_quantity Molar_energy_gradient_quantity;
      
    public:

      inline void operator()(const ConformationType& C, const CovalentStructure& S, const std::pair<Particle_rep, Particle_rep>& p, std::vector<Molar_energy_gradient_quantity>& gradient)const;
      
    };//end class T_Molecular_potential_energy_electrostatic_gradient
        
    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_gradient_contribution,
       
       Contribution of an energy gradient term to the potential energy gradient function.,

       \details It uses the Visitor for iterating over all interesting
       tuples of particles for computing the term given by Term.

       \tparam Visitor : model of a class defining the Iterator type\, the begin() and end() static methods for iterating over all interesting tuples of particles

       \tparam Term model of functor taking a tuple of particles as input and returning their contribution to the energy function for the given term.

       \tparam Terms With C++11\, it is possible to add different terms using the same visitor through the variadic template feature.

       }
    */  
#ifndef BOOST_NO_CXX11_VARIADIC_TEMPLATES
    template <class Visitor, class Term, typename... Terms>
    class T_Molecular_potential_energy_gradient_contribution
    {
      
    public:

      typedef T_Molecular_potential_energy_gradient_contribution<Visitor, Term, Terms...> Self;

      typedef typename Term::Conformation                              Conformation;

      typedef typename Visitor::Covalent_structure                     Covalent_structure;

      typedef typename Term::Molar_energy_gradient_quantity            Molar_energy_gradient_quantity;

      typedef typename Term::FT                                        FT;
           
    public:

      inline void operator()(const Conformation& C, const Covalent_structure& S, std::vector<Molar_energy_gradient_quantity>& gradient)const;
	
    };//end class T_Molecular_potential_energy_contribution
    
    template <class Visitor, class Term>
    class T_Molecular_potential_energy_gradient_contribution<Visitor, Term>
    {
      
    public:

      typedef T_Molecular_potential_energy_gradient_contribution<Visitor, Term> Self;

      typedef typename Term::Conformation                              Conformation;

      typedef typename Visitor::Covalent_structure                     Covalent_structure;

      typedef typename Term::FT                                        FT;
      typedef typename Term::Molar_energy_gradient_quantity            Molar_energy_gradient_quantity;
           
    public:

      inline void operator()(const Conformation& C, const Covalent_structure& S, std::vector<Molar_energy_gradient_quantity>& gradient)const;
	
    };//end class T_Molecular_potential_energy_contribution
#else
    template <class Visitor, class Term>
    class T_Molecular_potential_energy_gradient_contribution
    {
      
    public:

      typedef T_Molecular_potential_energy_gradient_contribution<Visitor, Term> Self;

      typedef typename Term::Conformation                              Conformation;

      typedef typename Visitor::Covalent_structure                     Covalent_structure;

      typedef typename Term::FT                                        FT;
      typedef typename Term::Molar_energy_gradient_quantity            Molar_energy_gradient_quantity;
           
    public:

      inline void operator()(const Conformation& C, const Covalent_structure& S, std::vector<Molar_energy_gradient_quantity>& gradient)const;
	
    };//end class T_Molecular_potential_energy_contribution

#endif
    
    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_gradient,
       
       Sum of the contributions of an energy gradient term to the potential energy gradient function.,

       \details Sum of the contributions of an energy gradient term to
       the potential energy gradient function.


       }
    */  
#ifndef BOOST_NO_CXX11_VARIADIC_TEMPLATES
    template <class Contribution, typename... Contributions>
    class T_Molecular_potential_energy_gradient
    {
      
    public:

      typedef T_Molecular_potential_energy_gradient<Contribution, Contributions...> Self;

      typedef typename Contribution::Conformation Conformation;

      typedef typename Contribution::FT           FT;

      typedef typename Contribution::Covalent_structure Covalent_structure;
      
      typedef typename Contribution::Molar_energy_gradient_quantity            Molar_energy_gradient_quantity;
           
    public:

      inline void operator()(const Conformation& C, const Covalent_structure& S, std::vector<Molar_energy_gradient_quantity>& gradient)const;
	
    };//end class T_Molecular_potential_energy_contribution
    
    template <class Contribution>
    class T_Molecular_potential_energy_gradient<Contribution>
    {
      
    public:

      typedef T_Molecular_potential_energy_gradient<Contribution> Self;
      
      typedef typename Contribution::Conformation Conformation;

      typedef typename Contribution::FT           FT;

      typedef typename Contribution::Covalent_structure Covalent_structure;
        
      typedef typename Contribution::Molar_energy_gradient_quantity            Molar_energy_gradient_quantity;
      
    public:

      inline void operator()(const Conformation& C, const Covalent_structure& S, std::vector<Molar_energy_gradient_quantity>& gradient)const;
	
    };//end class T_Molecular_potential_energy_gradient
#endif
        
    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_numerical_gradient,
       
       Computes numerically the gradient of a potential energy function.,

       \details Given an epsilon value eps\, it computes the value
       (f(x+eps)- f(x))/eps for each coordinate x\, providing a naive
       numerical approximation of the gradient of f.
       }
    */  
    template <class MolecularPotentialEnergy, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_numerical_gradient
    {
      
    public:

      typedef T_Molecular_potential_energy_numerical_gradient<MolecularPotentialEnergy, PotentialEnergyParameters> Self;
      
      typedef typename MolecularPotentialEnergy::Conformation Conformation;

      typedef typename MolecularPotentialEnergy::FT           FT;

      typedef typename MolecularPotentialEnergy::Covalent_structure Covalent_structure;
        
      typedef typename PotentialEnergyParameters::Unit_system_traits::Molar_energy_quantity Molar_energy_quantity;
      
      typedef typename PotentialEnergyParameters::Unit_system_traits::Molar_energy_gradient_quantity Molar_energy_gradient_quantity;
      
    public:

      inline void operator()(const Conformation& C, const Covalent_structure& S, std::vector<Molar_energy_gradient_quantity>& gradient, const FT& epsilon = 0.00001)const;
	
    };//end class T_Molecular_potential_energy_numerical_gradient

    
    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_covalent_structure_bond_length_gradient<ConformationType, CovalentStructure>::FT*
    T_Molecular_covalent_structure_bond_length_gradient<ConformationType, CovalentStructure>::operator()(const ConformationType& C, const CovalentStructure& S, Particle_rep p, Particle_rep q)const
    {
      FT d = Internal_coordinates().get_distance(C, S, p, q);
      FT* gradient = new FT[6];
      for(std::size_t i = 0; i < 6; i++)
	gradient[i] = 0;
      if(d == 0)
	{
	  return gradient;
	}
      
      for(std::size_t i = 0; i < 6; i++)
	gradient[i] = 1./d;
      
      gradient[0] *= S.get_x(C, p) - S.get_x(C, q);
      gradient[1] *= S.get_y(C, p) - S.get_y(C, q);
      gradient[2] *= S.get_z(C, p) - S.get_z(C, q);
      gradient[3] *= S.get_x(C, q) - S.get_x(C, p);
      gradient[4] *= S.get_y(C, q) - S.get_y(C, p);
      gradient[5] *= S.get_z(C, q) - S.get_z(C, p);

      //No unit
      return gradient;
    }
        
    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_covalent_structure_bond_angle_gradient<ConformationType, CovalentStructure>::FT*
    T_Molecular_covalent_structure_bond_angle_gradient<ConformationType, CovalentStructure>::operator()(const ConformationType& C, const CovalentStructure& S, const Bond_angle_rep& angle)const
    {
      typename CovalentStructure::Particle_rep p = S.get_particle_rep(angle, 0);
      typename CovalentStructure::Particle_rep q = S.get_particle_rep(angle, 1);
      typename CovalentStructure::Particle_rep r = S.get_particle_rep(angle, 2);
      FT xi = S.get_x(C, p);
      FT yi = S.get_y(C, p);
      FT zi = S.get_z(C, p);
      FT xj = S.get_x(C, q);
      FT yj = S.get_y(C, q);
      FT zj = S.get_z(C, q);
      FT xk = S.get_x(C, r);
      FT yk = S.get_y(C, r);
      FT zk = S.get_z(C, r);
      FT* gradient = new FT[9];
      for(std::size_t i = 0; i < 9; i++)
	gradient[i] = 0;

      FT div = CGAL::sqrt(-std::pow((xi - xj)*(-xj + xk) + (yi - yj)*(-yj + yk) + (zi - zj)*(-zj + zk), 2)/((std::pow(xi - xj, 2) + std::pow(yi - yj, 2) + std::pow(zi - zj, 2))*(std::pow(-xj + xk, 2) + std::pow(-yj + yk, 2) + std::pow(-zj + zk, 2))) + 1);
      if(div == 0)
	{
	  return gradient;
	}
      
      gradient[0] = (-((-xi + xj)*((xi - xj)*(-xj + xk) + (yi - yj)*(-yj + yk) + (zi - zj)*(-zj + zk))/(std::pow(std::pow(xi - xj, 2) + std::pow(yi - yj, 2) + std::pow(zi - zj, 2), 1.5)*CGAL::sqrt(std::pow(-xj + xk, 2) + std::pow(-yj + yk, 2) + std::pow(-zj + zk, 2))) + (-xj + xk)/(CGAL::sqrt(std::pow(xi - xj, 2) + std::pow(yi - yj, 2) + std::pow(zi - zj, 2))*CGAL::sqrt(std::pow(-xj + xk, 2) + std::pow(-yj + yk, 2) + std::pow(-zj + zk, 2))))/div);
      
      gradient[1] = (-((-yi + yj)*((xi - xj)*(-xj + xk) + (yi - yj)*(-yj + yk) + (zi - zj)*(-zj + zk))/(std::pow(std::pow(xi - xj, 2) + std::pow(yi - yj, 2) + std::pow(zi - zj, 2), 1.5)*CGAL::sqrt(std::pow(-xj + xk, 2) + std::pow(-yj + yk, 2) + std::pow(-zj + zk, 2))) + (-yj + yk)/(CGAL::sqrt(std::pow(xi - xj, 2) + std::pow(yi - yj, 2) + std::pow(zi - zj, 2))*CGAL::sqrt(std::pow(-xj + xk, 2) + std::pow(-yj + yk, 2) + std::pow(-zj + zk, 2))))/div);
      
      gradient[2] = (-((-zi + zj)*((xi - xj)*(-xj + xk) + (yi - yj)*(-yj + yk) + (zi - zj)*(-zj + zk))/(std::pow(std::pow(xi - xj, 2) + std::pow(yi - yj, 2) + std::pow(zi - zj, 2), 1.5)*CGAL::sqrt(std::pow(-xj + xk, 2) + std::pow(-yj + yk, 2) + std::pow(-zj + zk, 2))) + (-zj + zk)/(CGAL::sqrt(std::pow(xi - xj, 2) + std::pow(yi - yj, 2) + std::pow(zi - zj, 2))*CGAL::sqrt(std::pow(-xj + xk, 2) + std::pow(-yj + yk, 2) + std::pow(-zj + zk, 2))))/div);
      
      gradient[3] = (-((xi - xj)*((xi - xj)*(-xj + xk) + (yi - yj)*(-yj + yk) + (zi - zj)*(-zj + zk))/(std::pow(std::pow(xi - xj, 2) + std::pow(yi - yj, 2) + std::pow(zi - zj, 2), 1.5)*CGAL::sqrt(std::pow(-xj + xk, 2) + std::pow(-yj + yk, 2) + std::pow(-zj + zk, 2))) + (-xj + xk)*((xi - xj)*(-xj + xk) + (yi - yj)*(-yj + yk) + (zi - zj)*(-zj + zk))/(CGAL::sqrt(std::pow(xi - xj, 2) + std::pow(yi - yj, 2) + std::pow(zi - zj, 2))*std::pow(std::pow(-xj + xk, 2) + std::pow(-yj + yk, 2) + std::pow(-zj + zk, 2), 1.5)) + (-xi + 2*xj - xk)/(CGAL::sqrt(std::pow(xi - xj, 2) + std::pow(yi - yj, 2) + std::pow(zi - zj, 2))*CGAL::sqrt(std::pow(-xj + xk, 2) + std::pow(-yj + yk, 2) + std::pow(-zj + zk, 2))))/div);
      
      gradient[4] = (-((yi - yj)*((xi - xj)*(-xj + xk) + (yi - yj)*(-yj + yk) + (zi - zj)*(-zj + zk))/(std::pow(std::pow(xi - xj, 2) + std::pow(yi - yj, 2) + std::pow(zi - zj, 2), 1.5)*CGAL::sqrt(std::pow(-xj + xk, 2) + std::pow(-yj + yk, 2) + std::pow(-zj + zk, 2))) + (-yj + yk)*((xi - xj)*(-xj + xk) + (yi - yj)*(-yj + yk) + (zi - zj)*(-zj + zk))/(CGAL::sqrt(std::pow(xi - xj, 2) + std::pow(yi - yj, 2) + std::pow(zi - zj, 2))*std::pow(std::pow(-xj + xk, 2) + std::pow(-yj + yk, 2) + std::pow(-zj + zk, 2), 1.5)) + (-yi + 2*yj - yk)/(CGAL::sqrt(std::pow(xi - xj, 2) + std::pow(yi - yj, 2) + std::pow(zi - zj, 2))*CGAL::sqrt(std::pow(-xj + xk, 2) + std::pow(-yj + yk, 2) + std::pow(-zj + zk, 2))))/div);
      
      gradient[5] = (-((zi - zj)*((xi - xj)*(-xj + xk) + (yi - yj)*(-yj + yk) + (zi - zj)*(-zj + zk))/(std::pow(std::pow(xi - xj, 2) + std::pow(yi - yj, 2) + std::pow(zi - zj, 2), 1.5)*CGAL::sqrt(std::pow(-xj + xk, 2) + std::pow(-yj + yk, 2) + std::pow(-zj + zk, 2))) + (-zj + zk)*((xi - xj)*(-xj + xk) + (yi - yj)*(-yj + yk) + (zi - zj)*(-zj + zk))/(CGAL::sqrt(std::pow(xi - xj, 2) + std::pow(yi - yj, 2) + std::pow(zi - zj, 2))*std::pow(std::pow(-xj + xk, 2) + std::pow(-yj + yk, 2) + std::pow(-zj + zk, 2), 1.5)) + (-zi + 2*zj - zk)/(CGAL::sqrt(std::pow(xi - xj, 2) + std::pow(yi - yj, 2) + std::pow(zi - zj, 2))*CGAL::sqrt(std::pow(-xj + xk, 2) + std::pow(-yj + yk, 2) + std::pow(-zj + zk, 2))))/div);
      
      gradient[6] = (-((xi - xj)/(CGAL::sqrt(std::pow(xi - xj, 2) + std::pow(yi - yj, 2) + std::pow(zi - zj, 2))*CGAL::sqrt(std::pow(-xj + xk, 2) + std::pow(-yj + yk, 2) + std::pow(-zj + zk, 2))) + (xj - xk)*((xi - xj)*(-xj + xk) + (yi - yj)*(-yj + yk) + (zi - zj)*(-zj + zk))/(CGAL::sqrt(std::pow(xi - xj, 2) + std::pow(yi - yj, 2) + std::pow(zi - zj, 2))*std::pow(std::pow(-xj + xk, 2) + std::pow(-yj + yk, 2) + std::pow(-zj + zk, 2), 1.5)))/div);
      
      gradient[7] = (-((yi - yj)/(CGAL::sqrt(std::pow(xi - xj, 2) + std::pow(yi - yj, 2) + std::pow(zi - zj, 2))*CGAL::sqrt(std::pow(-xj + xk, 2) + std::pow(-yj + yk, 2) + std::pow(-zj + zk, 2))) + (yj - yk)*((xi - xj)*(-xj + xk) + (yi - yj)*(-yj + yk) + (zi - zj)*(-zj + zk))/(CGAL::sqrt(std::pow(xi - xj, 2) + std::pow(yi - yj, 2) + std::pow(zi - zj, 2))*std::pow(std::pow(-xj + xk, 2) + std::pow(-yj + yk, 2) + std::pow(-zj + zk, 2), 1.5)))/div);
      
      gradient[8] = (-((zi - zj)/(CGAL::sqrt(std::pow(xi - xj, 2) + std::pow(yi - yj, 2) + std::pow(zi - zj, 2))*CGAL::sqrt(std::pow(-xj + xk, 2) + std::pow(-yj + yk, 2) + std::pow(-zj + zk, 2))) + (zj - zk)*((xi - xj)*(-xj + xk) + (yi - yj)*(-yj + yk) + (zi - zj)*(-zj + zk))/(CGAL::sqrt(std::pow(xi - xj, 2) + std::pow(yi - yj, 2) + std::pow(zi - zj, 2))*std::pow(std::pow(-xj + xk, 2) + std::pow(-yj + yk, 2) + std::pow(-zj + zk, 2), 1.5)))/div);

      return gradient;
    }
        
        
    template <class ConformationType, class CovalentStructure>
    typename T_Molecular_covalent_structure_torsion_angle_gradient<ConformationType, CovalentStructure>::FT*
    T_Molecular_covalent_structure_torsion_angle_gradient<ConformationType, CovalentStructure>::operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle)const
    {
      CGAL::Sign sign = Internal_coordinates().get_sign_of_torsion_angle(C, S, angle);
      
      typename CovalentStructure::Particle_rep p = S.get_particle_rep(angle, 0);
      typename CovalentStructure::Particle_rep q = S.get_particle_rep(angle, 1);
      typename CovalentStructure::Particle_rep r = S.get_particle_rep(angle, 2);
      typename CovalentStructure::Particle_rep s = S.get_particle_rep(angle, 3);
      FT xi = S.get_x(C, p);
      FT yi = S.get_y(C, p);
      FT zi = S.get_z(C, p);
      FT xj = S.get_x(C, q);
      FT yj = S.get_y(C, q);
      FT zj = S.get_z(C, q);
      FT xk = S.get_x(C, r);
      FT yk = S.get_y(C, r);
      FT zk = S.get_z(C, r);
      FT xl = S.get_x(C, s);
      FT yl = S.get_y(C, s);
      FT zl = S.get_z(C, s);
      FT* gradient = new FT[12];
      for(std::size_t i = 0; i < 12; i++)
	gradient[i] = 0;

      FT div = sign*CGAL::sqrt(-std::pow(((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj))*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk)) + (-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj))*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk)) + ((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj))*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk)), 2)/((std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2))*(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2))) + 1);
      if(div == 0)
	{
	  return gradient;
	}
      gradient[0] = -(((yj - yk)*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk)) + (-zj + zk)*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk)))/(CGAL::sqrt(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2))*CGAL::sqrt(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2))) + (-(2*yj - 2*yk)*((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj))/2 - (-2*zj + 2*zk)*(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj))/2)*(((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj))*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk)) + (-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj))*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk)) + ((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj))*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk)))/(std::pow(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2), 1.5)*CGAL::sqrt(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2))))/div;

      gradient[1] = -((-(-2*xj + 2*xk)*((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj))/2 - (2*zj - 2*zk)*((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj))/2)*(((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj))*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk)) + (-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj))*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk)) + ((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj))*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk)))/(std::pow(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2), 1.5)*CGAL::sqrt(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2))) + ((-xj + xk)*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk)) + (zj - zk)*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk)))/(CGAL::sqrt(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2))*CGAL::sqrt(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2))))/div;

      gradient[2] = -(((xj - xk)*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk)) + (-yj + yk)*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk)))/(CGAL::sqrt(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2))*CGAL::sqrt(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2))) + (-(2*xj - 2*xk)*(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj))/2 - (-2*yj + 2*yk)*((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj))/2)*(((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj))*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk)) + (-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj))*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk)) + ((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj))*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk)))/(std::pow(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2), 1.5)*CGAL::sqrt(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2))))/div;

      gradient[3] = -((-(-2*yi + 2*yk)*((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj))/2 - (2*zi - 2*zk)*(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj))/2)*(((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj))*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk)) + (-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj))*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk)) + ((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj))*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk)))/(std::pow(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2), 1.5)*CGAL::sqrt(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2))) + (-(2*yk - 2*yl)*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk))/2 - (-2*zk + 2*zl)*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk))/2)*(((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj))*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk)) + (-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj))*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk)) + ((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj))*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk)))/(CGAL::sqrt(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2))*std::pow(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2), 1.5)) + ((-yi + yk)*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk)) + (yk - yl)*((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj)) + (zi - zk)*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk)) + (-zk + zl)*(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj)))/(CGAL::sqrt(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2))*CGAL::sqrt(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2))))/div;

      gradient[4] = -((-(2*xi - 2*xk)*((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj))/2 - (-2*zi + 2*zk)*((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj))/2)*(((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj))*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk)) + (-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj))*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk)) + ((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj))*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk)))/(std::pow(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2), 1.5)*CGAL::sqrt(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2))) + (-(-2*xk + 2*xl)*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk))/2 - (2*zk - 2*zl)*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk))/2)*(((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj))*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk)) + (-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj))*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk)) + ((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj))*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk)))/(CGAL::sqrt(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2))*std::pow(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2), 1.5)) + ((xi - xk)*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk)) + (-xk + xl)*((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj)) + (-zi + zk)*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk)) + (zk - zl)*((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj)))/(CGAL::sqrt(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2))*CGAL::sqrt(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2))))/div;

      gradient[5] = -((-(-2*xi + 2*xk)*(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj))/2 - (2*yi - 2*yk)*((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj))/2)*(((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj))*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk)) + (-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj))*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk)) + ((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj))*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk)))/(std::pow(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2), 1.5)*CGAL::sqrt(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2))) + (-(2*xk - 2*xl)*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk))/2 - (-2*yk + 2*yl)*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk))/2)*(((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj))*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk)) + (-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj))*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk)) + ((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj))*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk)))/(CGAL::sqrt(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2))*std::pow(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2), 1.5)) + ((-xi + xk)*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk)) + (xk - xl)*(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj)) + (yi - yk)*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk)) + (-yk + yl)*((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj)))/(CGAL::sqrt(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2))*CGAL::sqrt(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2))))/div;

      gradient[6] = -((-(2*yi - 2*yj)*((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj))/2 - (-2*zi + 2*zj)*(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj))/2)*(((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj))*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk)) + (-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj))*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk)) + ((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj))*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk)))/(std::pow(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2), 1.5)*CGAL::sqrt(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2))) + (-(-2*yj + 2*yl)*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk))/2 - (2*zj - 2*zl)*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk))/2)*(((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj))*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk)) + (-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj))*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk)) + ((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj))*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk)))/(CGAL::sqrt(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2))*std::pow(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2), 1.5)) + ((yi - yj)*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk)) + (-yj + yl)*((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj)) + (-zi + zj)*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk)) + (zj - zl)*(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj)))/(CGAL::sqrt(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2))*CGAL::sqrt(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2))))/div;

      gradient[7] = -((-(-2*xi + 2*xj)*((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj))/2 - (2*zi - 2*zj)*((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj))/2)*(((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj))*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk)) + (-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj))*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk)) + ((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj))*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk)))/(std::pow(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2), 1.5)*CGAL::sqrt(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2))) + (-(2*xj - 2*xl)*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk))/2 - (-2*zj + 2*zl)*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk))/2)*(((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj))*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk)) + (-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj))*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk)) + ((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj))*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk)))/(CGAL::sqrt(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2))*std::pow(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2), 1.5)) + ((-xi + xj)*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk)) + (xj - xl)*((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj)) + (zi - zj)*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk)) + (-zj + zl)*((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj)))/(CGAL::sqrt(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2))*CGAL::sqrt(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2))))/div;

      gradient[8] = -((-(2*xi - 2*xj)*(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj))/2 - (-2*yi + 2*yj)*((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj))/2)*(((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj))*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk)) + (-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj))*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk)) + ((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj))*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk)))/(std::pow(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2), 1.5)*CGAL::sqrt(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2))) + (-(-2*xj + 2*xl)*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk))/2 - (2*yj - 2*yl)*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk))/2)*(((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj))*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk)) + (-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj))*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk)) + ((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj))*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk)))/(CGAL::sqrt(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2))*std::pow(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2), 1.5)) + ((xi - xj)*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk)) + (-xj + xl)*(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj)) + (-yi + yj)*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk)) + (yj - yl)*((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj)))/(CGAL::sqrt(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2))*CGAL::sqrt(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2))))/div;

      gradient[9] = -(((yj - yk)*((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj)) + (-zj + zk)*(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj)))/(CGAL::sqrt(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2))*CGAL::sqrt(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2))) + (-(2*yj - 2*yk)*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk))/2 - (-2*zj + 2*zk)*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk))/2)*(((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj))*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk)) + (-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj))*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk)) + ((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj))*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk)))/(CGAL::sqrt(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2))*std::pow(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2), 1.5)))/div;

      gradient[10] = -((-(-2*xj + 2*xk)*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk))/2 - (2*zj - 2*zk)*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk))/2)*(((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj))*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk)) + (-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj))*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk)) + ((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj))*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk)))/(CGAL::sqrt(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2))*std::pow(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2), 1.5)) + ((-xj + xk)*((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj)) + (zj - zk)*((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj)))/(CGAL::sqrt(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2))*CGAL::sqrt(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2))))/div;

      gradient[11] = -(((xj - xk)*(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj)) + (-yj + yk)*((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj)))/(CGAL::sqrt(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2))*CGAL::sqrt(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2))) + (-(2*xj - 2*xk)*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk))/2 - (-2*yj + 2*yk)*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk))/2)*(((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj))*((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk)) + (-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj))*(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk)) + ((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj))*((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk)))/(CGAL::sqrt(std::pow((-xi + xj)*(-yj + yk) - (-xj + xk)*(-yi + yj), 2) + std::pow(-(-xi + xj)*(-zj + zk) + (-xj + xk)*(-zi + zj), 2) + std::pow((-yi + yj)*(-zj + zk) - (-yj + yk)*(-zi + zj), 2))*std::pow(std::pow((-xj + xk)*(-yk + yl) - (-xk + xl)*(-yj + yk), 2) + std::pow(-(-xj + xk)*(-zk + zl) + (-xk + xl)*(-zj + zk), 2) + std::pow((-yj + yk)*(-zk + zl) - (-yk + yl)*(-zj + zk), 2), 1.5)))/div;

      return gradient;

    }
        
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    void
    T_Molecular_potential_energy_bond_length_gradient_harmonic<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Bond_rep& bond, std::vector<Molar_energy_gradient_quantity>& gradient)const
    {
      std::pair<typename CovalentStructure::Particle_rep, typename CovalentStructure::Particle_rep> p = S.get_particles(bond);
      T_Molecular_covalent_structure_bond_length_gradient<ConformationType, CovalentStructure> bond_length_gradient;
      FT* g = bond_length_gradient(C, S, p.first, p.second);
      auto d = Internal_coordinates().get_distance(C, S, p.first, p.second)*PotentialEnergyParameters::Unit_system_traits::angstroms;
      /*auto k = PotentialEnergyParameters::get_bond_length_force_constant(S, p.first, p.second);
      auto d0 = PotentialEnergyParameters::get_equilibrium_bond_length(S, p.first, p.second);*/
      auto k = PotentialEnergyParameters::get_bond_length_force_constant(S,bond);
      auto d0 = PotentialEnergyParameters::get_equilibrium_bond_length(S, bond);
      
      gradient[3*S.get_model_position(p.first )+0] += g[0]*k*(d-d0);
      gradient[3*S.get_model_position(p.first )+1] += g[1]*k*(d-d0);
      gradient[3*S.get_model_position(p.first )+2] += g[2]*k*(d-d0);
      gradient[3*S.get_model_position(p.second)+0] += g[3]*k*(d-d0);
      gradient[3*S.get_model_position(p.second)+1] += g[4]*k*(d-d0);
      gradient[3*S.get_model_position(p.second)+2] += g[5]*k*(d-d0);   
    }
    
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    void
    T_Molecular_potential_energy_bond_angle_gradient_harmonic<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Bond_angle_rep& angle, std::vector<Molar_energy_gradient_quantity>& gradient)const
    {
      T_Molecular_covalent_structure_bond_angle_gradient<ConformationType, CovalentStructure> bond_angle_gradient;
      FT* g = bond_angle_gradient(C, S, angle);
      auto theta = Internal_coordinates().get_bond_angle(C, S, angle)*Unit_system_traits::radians;
      /*auto k = PotentialEnergyParameters::get_bond_angle_force_constant
								  (S,
								   S.get_particle_rep(angle, 0),
								   S.get_particle_rep(angle, 1),
                                                                   S.get_particle_rep(angle, 2));*/
      auto k = PotentialEnergyParameters::get_bond_angle_force_constant(S,angle);
      /*auto theta0 = PotentialEnergyParameters::get_equilibrium_bond_angle
	(S,
	 S.get_particle_rep(angle, 0),
	 S.get_particle_rep(angle, 1),
         S.get_particle_rep(angle, 2));*/
      auto theta0 = PotentialEnergyParameters::get_equilibrium_bond_angle(S,angle);
      
      for(std::size_t i = 0; i < 3; i++)
	for(std::size_t j = 0; j < 3; j++)
	  gradient[3*S.get_model_position(S.get_particle_rep(angle, i))+j] += g[3*i+j]*k*(theta - theta0)*Unit_system_traits::radians/Unit_system_traits::angstroms;
    }
    
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    void
    T_Molecular_potential_energy_bond_angle_gradient_Urey_Bradley<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Bond_angle_rep& angle, std::vector<Molar_energy_gradient_quantity>& gradient)const
    {
      T_Molecular_covalent_structure_bond_length_gradient<ConformationType, CovalentStructure> bond_length_gradient;
      FT* g = bond_length_gradient(C, S, S.get_particle_rep(angle, 0), S.get_particle_rep(angle, 2));
      auto d = Internal_coordinates().get_distance(C, S, S.get_particle_rep(angle, 0), S.get_particle_rep(angle, 2))*Unit_system_traits::angstroms;
      auto k = PotentialEnergyParameters::get_Urey_Bradley_force_constant
	(S,
	 S.get_particle_rep(angle, 0),
	 S.get_particle_rep(angle, 1),
	 S.get_particle_rep(angle, 2));
      auto d0 = PotentialEnergyParameters::get_equilibrium_Urey_Bradley
	(S,
	 S.get_particle_rep(angle, 0),
	 S.get_particle_rep(angle, 1),
	 S.get_particle_rep(angle, 2));
      
      gradient[3*S.get_model_position(S.get_particle_rep(angle, 0))+0] += g[0]*2*k*(d - d0);
      gradient[3*S.get_model_position(S.get_particle_rep(angle, 0))+1] += g[1]*2*k*(d - d0);
      gradient[3*S.get_model_position(S.get_particle_rep(angle, 0))+2] += g[2]*2*k*(d - d0);
      gradient[3*S.get_model_position(S.get_particle_rep(angle, 2))+0] += g[3]*2*k*(d - d0);
      gradient[3*S.get_model_position(S.get_particle_rep(angle, 2))+1] += g[4]*2*k*(d - d0);
      gradient[3*S.get_model_position(S.get_particle_rep(angle, 2))+2] += g[5]*2*k*(d - d0);
    }
    
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    void
    T_Molecular_potential_energy_torsion_angle_gradient_harmonic<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle, std::vector<Molar_energy_gradient_quantity>& gradient)const
    {
      T_Molecular_covalent_structure_torsion_angle_gradient<ConformationType, CovalentStructure> torsion_angle_gradient;
      FT* g = torsion_angle_gradient(C, S, angle);
      auto phi = Internal_coordinates().get_torsion_angle(C, S, angle)*Unit_system_traits::radians;
      auto k = PotentialEnergyParameters::get_improper_angle_force_constant
	(S,
	 S.get_particle_rep(angle, 0),
	 S.get_particle_rep(angle, 1),
	 S.get_particle_rep(angle, 2),
	 S.get_particle_rep(angle, 3));
      auto phi0 = PotentialEnergyParameters::get_equilibrium_improper_angle
	(S,
	 S.get_particle_rep(angle, 0),
	 S.get_particle_rep(angle, 1),
	 S.get_particle_rep(angle, 2),
	 S.get_particle_rep(angle, 3));

      for(std::size_t i = 0; i < 4; i++)
	for(std::size_t j = 0; j < 3; j++)
	  gradient[3*S.get_model_position(S.get_particle_rep(angle, i))+j] += g[3*i+j]*k*(phi - phi0)*Unit_system_traits::radians/Unit_system_traits::angstroms;     
    }
    
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    void
    T_Molecular_potential_energy_torsion_angle_gradient_periodic<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle, std::vector<Molar_energy_gradient_quantity>& gradient)const
    {
      T_Molecular_covalent_structure_torsion_angle_gradient<ConformationType, CovalentStructure> torsion_angle_gradient;
      FT* g = torsion_angle_gradient(C, S, angle);
      FT phi = Internal_coordinates().get_torsion_angle(C, S, angle);
      //By convention :
      //-- if cis configuration, the angle should be close to 0
      //-- if trans configuration, the angle should be close to PI
      typename Internal_coordinates::Isomerism_type orientation = Internal_coordinates().get_cis_trans_orientation(C, S, angle);
      if(orientation == CGAL::sign(2*CGAL::abs(phi) - CGAL_PI))
	phi = CGAL::sign(phi)*(CGAL_PI - CGAL::abs(phi));

      /*const std::map<unsigned, typename Unit_system_traits::Angle_quantity>* phi0s = PotentialEnergyParameters::get_equilibrium_torsion_angles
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
         S.get_particle_rep(angle, 3));*/

      /*if(ks == NULL || phi0s == NULL)
        return;*/
      
      /*assert(ks->size() == phi0s->size());
      typename std::map<unsigned, Molar_energy_quantity>::const_iterator jt = ks->begin();
      Molar_energy_quantity val = 0;
      for(typename std::map<unsigned, typename Unit_system_traits::Angle_quantity>::const_iterator it = phi0s->begin();  it != phi0s->end(); it++,jt++)
	{
	  FT pn = it->first;	  
	  auto phi0 = it->second;
	  auto k = jt->second;
	  val += -k*pn*SBL::GT::Trigonometric_interval_kernel::Get_sinus()(pn*phi - Unit_system_traits::value(phi0));
        }*/

      Molar_energy_quantity val = 0;
      for(unsigned i = 0; i < PotentialEnergyParameters::get_torsion_angle_number_of_periods(S,angle);i++){

          auto params = PotentialEnergyParameters::get_torsion_angle_parameters(S,angle,i);
          FT pn = std::get<0>(params);
          auto phi0 = std::get<1>(params);
          auto k = std::get<2>(params);
          val += -k*pn*SBL::GT::Trigonometric_interval_kernel::Get_sinus()(pn*phi - Unit_system_traits::value(phi0));
      }

      
      if(orientation == CGAL::sign(2*CGAL::abs(phi) - CGAL_PI))
	val *= -1;

      for(std::size_t i = 0; i < 4; i++)
	for(std::size_t j = 0; j < 3; j++)
	  gradient[3*S.get_model_position(S.get_particle_rep(angle, i))+j] += g[3*i+j]*val/Unit_system_traits::angstroms;
    }
    
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    void
    T_Molecular_potential_energy_torsion_angle_gradient_Fourier<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle, std::vector<Molar_energy_gradient_quantity>& gradient)const
    {
      T_Molecular_covalent_structure_torsion_angle_gradient<ConformationType, CovalentStructure> torsion_angle_gradient;
      FT* g = torsion_angle_gradient(C, S, angle);
      auto phi = Internal_coordinates().get_torsion_angle(C, S, angle)*Unit_system_traits::radians;
      //By convention :
      //-- if cis configuration, the angle should be close to 0
      //-- if trans configuration, the angle should be close to PI
      typename Internal_coordinates::Isomerism_type orientation = Internal_coordinates().get_cis_trans_orientation(C, S, angle);
      if(orientation == CGAL::sign(2*CGAL::abs(phi) - CGAL_PI))
	phi = CGAL::sign(phi)*(CGAL_PI - CGAL::abs(phi));
     
      auto a = PotentialEnergyParameters::get_dihedral_coefficient(S, S.get_particle_rep(angle, 0), 0);
      auto b = PotentialEnergyParameters::get_dihedral_coefficient(S, S.get_particle_rep(angle, 0), 1);
      auto c = PotentialEnergyParameters::get_dihedral_coefficient(S, S.get_particle_rep(angle, 0), 2);
      auto d = PotentialEnergyParameters::get_dihedral_coefficient(S, S.get_particle_rep(angle, 0), 3);
      
      
      FT sin1 = -SBL::GT::Trigonometric_interval_kernel::Get_sinus()(Unit_system_traits::value(phi));
      FT sin2 = -SBL::GT::Trigonometric_interval_kernel::Get_sinus()(Unit_system_traits::value(2*phi));
      FT sin3 = -SBL::GT::Trigonometric_interval_kernel::Get_sinus()(Unit_system_traits::value(3*phi));
      FT sin4 = -SBL::GT::Trigonometric_interval_kernel::Get_sinus()(Unit_system_traits::value(4*phi));

      auto val = a*sin1 - b*sin2 + c*sin3 - d*sin4;
      if(orientation == CGAL::sign(2*CGAL::abs(phi) - CGAL_PI))
	val *= -1;
      
      for(std::size_t i = 0; i < 4; i++)
	for(std::size_t j = 0; j < 3; j++)
	  gradient[3*S.get_model_position(S.get_particle_rep(angle, i))+j] += g[3*i+j]*val/Unit_system_traits::angstroms;
    }
    
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    void
    T_Molecular_potential_energy_torsion_angle_gradient_Ryckaert_Bellemans<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle, std::vector<Molar_energy_gradient_quantity>& gradient)const
    {   
      T_Molecular_covalent_structure_torsion_angle_gradient<ConformationType, CovalentStructure> torsion_angle_gradient;
      FT* g = torsion_angle_gradient(C, S, angle);
      auto phi = Internal_coordinates().get_torsion_angle(C, S, angle)*Unit_system_traits::radians;
      //By convention :
      //-- if cis configuration, the angle should be close to 0
      //-- if trans configuration, the angle should be close to PI
      typename Internal_coordinates::Isomerism_type orientation = Internal_coordinates().get_cis_trans_orientation(C, S, angle);
      if(orientation == CGAL::sign(2*CGAL::abs(phi) - CGAL_PI))
	phi = CGAL::sign(phi)*(CGAL_PI - CGAL::abs(phi));
      
      //Values obtained from Gromacs
      auto C1 = 12.16*Unit_system_traits::kilojoule/Unit_system_traits::moles/Unit_system_traits::radians;
      auto C2 = -13.12*Unit_system_traits::kilojoule/Unit_system_traits::moles/Unit_system_traits::radians;
      auto C3 = -3.06*Unit_system_traits::kilojoule/Unit_system_traits::moles/Unit_system_traits::radians;
      auto C4 = 26.24*Unit_system_traits::kilojoule/Unit_system_traits::moles/Unit_system_traits::radians;
      auto C5 = -31.5*Unit_system_traits::kilojoule/Unit_system_traits::moles/Unit_system_traits::radians;
      
      FT cos1 = SBL::GT::Trigonometric_interval_kernel::Get_cosine()(Unit_system_traits::value(phi - CGAL_PI));
      FT sin1 = -SBL::GT::Trigonometric_interval_kernel::Get_sinus()(Unit_system_traits::value(phi - CGAL_PI));
      FT cos2 = cos1*cos1;
      FT sin2 = 2*cos1*sin1;
      FT sin3 = cos1*sin2 + sin1*cos2;
      FT cos4 = cos2*cos2;
      FT sin4 = sin2*sin2;
      FT sin5 = sin4*cos1 + cos4*sin1;

      FT val = (C1*sin1 + C2*sin2 + C3*sin3 + C4*sin4 + C5*sin5);
      if(orientation == CGAL::sign(2*CGAL::abs(phi) - CGAL_PI))
	val *= -1;
      
      
      for(std::size_t i = 0; i < 4; i++)
	for(std::size_t j = 0; j < 3; j++)
	  gradient[3*S.get_model_position(S.get_particle_rep(angle, i))+j] += g[3*i+j]*val*Unit_system_traits::radians/Unit_system_traits::angstroms;
    }
    
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    void
    T_Molecular_potential_energy_torsion_angle_gradient_in_linear_structure<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle, std::vector<Molar_energy_gradient_quantity>& gradient)const
    {
      T_Molecular_covalent_structure_torsion_angle_gradient<ConformationType, CovalentStructure> torsion_angle_gradient;
      FT* g = torsion_angle_gradient(C, S, angle);
      
      Molar_energy_quantity a = PotentialEnergyParameters::get_dihedral_coefficient(S, S.get_particle_rep(angle, 0), 0);
      Molar_energy_quantity b = PotentialEnergyParameters::get_dihedral_coefficient(S, S.get_particle_rep(angle, 0), 1);
      Molar_energy_quantity c = PotentialEnergyParameters::get_dihedral_coefficient(S, S.get_particle_rep(angle, 0), 2);
      Molar_energy_quantity d = PotentialEnergyParameters::get_dihedral_coefficient(S, S.get_particle_rep(angle, 0), 3);

      FT phi = Internal_coordinates().get_torsion_angle(C, S, angle);
      FT sine    = SBL::GT::Trigonometric_interval_kernel::Get_sinus()(phi);
      FT sine2    = sine*sine;
      FT cosine2    = 1 - sine2;
      FT cosine    = CGAL::sqrt(cosine2);
      
      //f = a(1 + cos) + b(1 - cos) + c(1 + cos(4cos**2 - 3) + d/sqrt(2)(cos +sin)
      //f' = -a*sin + b*sin + 3c*sin - 12c*cos**2*sin + d/sqrt(2)(cos - sin)
      Molar_energy_quantity val = sine*(-a + b + 3.*c) -12.*c*cosine2*sine + d/CGAL::sqrt(2.)*(-sine + cosine);
      for(std::size_t i = 0; i < 4; i++)
	for(std::size_t j = 0; j < 3; j++)
	  gradient[3*S.get_model_position(S.get_particle_rep(angle, i))+j] += g[3*i+j]*val/Unit_system_traits::angstroms;
    }

    
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    void
    T_Molecular_potential_energy_Lennard_Jones_gradient<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const std::pair<Particle_rep, Particle_rep>& p, std::vector<Molar_energy_gradient_quantity>& gradient)const
    {	
      T_Molecular_covalent_structure_bond_length_gradient<ConformationType, CovalentStructure> bond_length_gradient;
      FT* g = bond_length_gradient(C, S, p.first, p.second);
      auto d = Internal_coordinates().get_distance(C, S, p.first, p.second)*Unit_system_traits::angstroms;
      auto d2 = d*d;
      auto d6 = d2*d2*d2;
      auto d7 = d6*d;
      auto eps = PotentialEnergyParameters::get_Lennard_Jones_epsilon_constant(S, p.first, p.second);
      auto rep = PotentialEnergyParameters::get_Lennard_Jones_repulsive_constant(S, p.first, p.second);
      auto att = PotentialEnergyParameters::get_Lennard_Jones_attractive_constant(S, p.first, p.second);

      auto val = - 6.*eps*(att + 2.*rep/d6)/d7;
      
      gradient[3*S.get_model_position(p.first )+0] += g[0]*val;
      gradient[3*S.get_model_position(p.first )+1] += g[1]*val;
      gradient[3*S.get_model_position(p.first )+2] += g[2]*val;
      gradient[3*S.get_model_position(p.second)+0] += g[3]*val;
      gradient[3*S.get_model_position(p.second)+1] += g[4]*val;
      gradient[3*S.get_model_position(p.second)+2] += g[5]*val;

    }
    
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    void
    T_Molecular_potential_energy_electrostatic_gradient<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const std::pair<Particle_rep, Particle_rep>& p, std::vector<Molar_energy_gradient_quantity>& gradient)const
    {
      auto eps0  = PotentialEnergyParameters::get_dielectric_constant(S, p.first, p.second);

      if(PotentialEnergyParameters::Unit_system_traits::value(eps0) == 0)
	{
	  gradient[3*S.get_model_position(p.first )+0] += 0.*Molar_energy_gradient_quantity();
	  gradient[3*S.get_model_position(p.first )+1] += 0.*Molar_energy_gradient_quantity();
	  gradient[3*S.get_model_position(p.first )+2] += 0.*Molar_energy_gradient_quantity();
	  gradient[3*S.get_model_position(p.second)+0] += 0.*Molar_energy_gradient_quantity();
	  gradient[3*S.get_model_position(p.second)+1] += 0.*Molar_energy_gradient_quantity();
	  gradient[3*S.get_model_position(p.second)+2] += 0.*Molar_energy_gradient_quantity();
	  return;
	}
      
      auto rij = Internal_coordinates().get_distance(C, S, p.first, p.second)*Unit_system_traits::angstroms;
      auto qi  = PotentialEnergyParameters::get_electrostatic_charge(S, p.first);
      auto qj  = PotentialEnergyParameters::get_electrostatic_charge(S, p.second);
      auto val = -qi*qj/(eps0*rij*rij);
      
      T_Molecular_covalent_structure_bond_length_gradient<ConformationType, CovalentStructure> bond_length_gradient;
      
      FT* g = bond_length_gradient(C, S, p.first, p.second);
      gradient[3*S.get_model_position(p.first )+0] += g[0]*val;
      gradient[3*S.get_model_position(p.first )+1] += g[1]*val;
      gradient[3*S.get_model_position(p.first )+2] += g[2]*val;
      gradient[3*S.get_model_position(p.second)+0] += g[3]*val;
      gradient[3*S.get_model_position(p.second)+1] += g[4]*val;
      gradient[3*S.get_model_position(p.second)+2] += g[5]*val;
    }

#ifndef BOOST_NO_CXX11_VARIADIC_TEMPLATES
    template <class Visitor, class Term, typename... Terms>
    void
    T_Molecular_potential_energy_gradient_contribution<Visitor, Term, Terms...>::operator()(const Conformation& C, const Covalent_structure& S, std::vector<Molar_energy_gradient_quantity>& gradient)const
    {
      T_Molecular_potential_energy_gradient_contribution<Visitor, Term>()(C, S, gradient);
      T_Molecular_potential_energy_gradient_contribution<Visitor, Terms...>()(C, S, gradient);
    }
    template <class Visitor, class Term>
    void
    T_Molecular_potential_energy_gradient_contribution<Visitor, Term>::operator()(const Conformation& C, const Covalent_structure& S, std::vector<Molar_energy_gradient_quantity>& gradient)const
    {
      Term term;
      if(gradient.empty())
	{
	  gradient.resize(3*std::distance(S.particles_begin(), S.particles_end()), Molar_energy_gradient_quantity()*0.);
	  gradient.reserve(3*std::distance(S.particles_begin(), S.particles_end()));
	}
      for(typename Visitor::Iterator it = Visitor::begin(S); it != Visitor::end(S); it++)
	  term(C, S, *it, gradient);
    }
#else
    template <class Visitor, class Term>
    void
    T_Molecular_potential_energy_gradient_contribution<Visitor, Term>::operator()(const Conformation& C, const Covalent_structure& S, std::vector<Molar_energy_gradient_quantity>& gradient)const
    {
      if(gradient.empty())
	{
	  gradient.resize(3*std::distance(S.particles_begin(), S.particles_end()), 0.*Molar_energy_gradient_quantity());
	  gradient.reserve(3*std::distance(S.particles_begin(), S.particles_end()));
	}
      Term term;
      for(typename Visitor::Iterator it = Visitor::begin(S); it != Visitor::end(S); it++)
	term(C, S, *it, gradient);
    }
#endif
    

#ifndef BOOST_NO_CXX11_VARIADIC_TEMPLATES
    template <class Contribution, typename... Contributions>
    void
    T_Molecular_potential_energy_gradient<Contribution, Contributions...>::operator()(const Conformation& C, const Covalent_structure& S, std::vector<Molar_energy_gradient_quantity>& gradient)const
    {
      T_Molecular_potential_energy_gradient<Contribution>()(C, S, gradient);
      T_Molecular_potential_energy_gradient<Contributions...>()(C, S, gradient);
    }
    template <class Contribution>
    void
    T_Molecular_potential_energy_gradient<Contribution>::operator()(const Conformation& C, const Covalent_structure& S, std::vector<Molar_energy_gradient_quantity>& gradient)const
    {
      Contribution c;
      if(gradient.empty())
	{
	  gradient.resize(3*std::distance(S.particles_begin(), S.particles_end()), 0.*Molar_energy_gradient_quantity());
	  gradient.reserve(3*std::distance(S.particles_begin(), S.particles_end()));
	}
      c(C, S, gradient);
    }
#endif

    template <class MolecularPotentialEnergy, class PotentialEnergyParameters>
    void
    T_Molecular_potential_energy_numerical_gradient<MolecularPotentialEnergy, PotentialEnergyParameters>::operator()
      (const Conformation& C, const Covalent_structure& S, std::vector<Molar_energy_gradient_quantity>& gradient, const FT& epsilon)const
    {
      MolecularPotentialEnergy energy;
      std::size_t dim = SBL::Models::T_Conformation_traits<Conformation>::dimension(C);
      gradient.reserve(dim);
      gradient.resize(dim, 0.*Molar_energy_gradient_quantity());
      Conformation Cx = C;
	for(std::size_t i = 0; i < dim; i++)
	  {
	    SBL::Models::T_Conformation_traits<Conformation>::at(Cx, i) += epsilon;
	    gradient[i] = (energy(Cx, S) - energy(C, S))/epsilon/PotentialEnergyParameters::Unit_system_traits::angstroms;
	    SBL::Models::T_Conformation_traits<Conformation>::at(Cx, i) -= epsilon;
	  }      
    }
  }//end namespace CSB

}//end namespace SBL

#endif
