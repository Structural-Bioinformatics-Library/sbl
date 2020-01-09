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
//                 Augustin Chevallier
//                 Tom Dreyfus
// Contact       : sbl-contact@inria.fr
//                
//
#ifndef _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_HESSIAN_HPP_
#define _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_HESSIAN_HPP_


/**
   \file Molecular_potential_energy_hessian.hpp
   \brief Hessian functors based on molecular potential energy functions defined in Molecular_potential_energy.hpp
   \author Frederic Cazals and Augustin Chevallier and Tom Dreyfus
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

#ifndef _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_TORSION_ANGLE_HESSIAN_PERIODIC_HPP_
#include <SBL/CSB/Molecular_potential_energy_torsion_angle_hessian_periodic.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_TORSION_ANGLE_HESSIAN_FOURIER_HPP_
#include <SBL/CSB/Molecular_potential_energy_torsion_angle_hessian_Fourier.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_TORSION_ANGLE_HESSIAN_IN_LINEAR_STRUCTURE_HPP_
#include <SBL/CSB/Molecular_potential_energy_torsion_angle_hessian_in_linear_structure.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_TORSION_ANGLE_HESSIAN_IN_RYCKAERT_BELLEMANS_HPP_
#include <SBL/CSB/Molecular_potential_energy_torsion_angle_hessian_Ryckaert_Bellemans.hpp>
#endif

namespace SBL
{
  namespace CSB
  {

    //List of classes
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_bond_length_hessian_harmonic;
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_bond_angle_hessian_harmonic;
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_bond_angle_hessian_Urey_Bradley;
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_torsion_angle_hessian_harmonic;
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_Lennard_Jones_hessian;
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_electrostatic_hessian;


#ifndef BOOST_NO_CXX11_VARIADIC_TEMPLATES
    template <class Visitor, class Term, typename... Terms>
    class T_Molecular_potential_energy_hessian_contribution;
    template <class Contribution, typename... Contributions>
    class T_Molecular_potential_energy_hessian;
#endif
    template <class MolecularPotentialEnergy, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_numerical_hessian;


    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_bond_length_hessian_harmonic,
       
       Defines the standard hessian associated to the bond length contribution.,

       \details Defines the standard hessian associated to the bond length contribution.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as the class SBL::IO::T_Potential_energy_parameters

       }
    */
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_bond_length_hessian_harmonic
    {

    public:

      typedef T_Molecular_potential_energy_bond_length_hessian_harmonic<ConformationType, CovalentStructure,
									PotentialEnergyParameters> Self;

      typedef ConformationType                   Conformation;

      typedef PotentialEnergyParameters          Potential_energy_parameters;

      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;

      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;

      typedef typename Conformation_traits::FT FT;

      typedef typename CovalentStructure::Bond_rep Bond_rep;

      typedef typename PotentialEnergyParameters::Unit_system_traits Unit_system_traits;

      typedef typename Unit_system_traits::Molar_energy_hessian_quantity Molar_energy_hessian_quantity;

    public:

      template <class Matrix>
      inline void operator()(const ConformationType& C, const CovalentStructure& S, const Bond_rep& bond, Matrix& hessian)const;

    };//end class T_Molecular_potential_energy_bond_length_hessian_harmonic


    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_bond_angle_hessian_harmonic,
       
       Defines the standard hessian associated to the bond angle contribution.,

       \details Defines the standard hessian associated to the bond angle contribution.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as the class SBL::IO::T_Potential_energy_parameters

       }
    */
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_bond_angle_hessian_harmonic
    {

    public:

      typedef T_Molecular_potential_energy_bond_angle_hessian_harmonic<ConformationType, CovalentStructure,
								       PotentialEnergyParameters> Self;

      typedef ConformationType                               Conformation;
      typedef PotentialEnergyParameters          Potential_energy_parameters;

      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;

      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;

      typedef typename Conformation_traits::FT FT;

      typedef typename CovalentStructure::Bond_angle_rep Bond_angle_rep;

      typedef typename PotentialEnergyParameters::Unit_system_traits Unit_system_traits;

      typedef typename Unit_system_traits::Molar_energy_hessian_quantity Molar_energy_hessian_quantity;

    public:

      template <class Matrix>
      inline void operator()(const ConformationType& C, const CovalentStructure& S, const Bond_angle_rep& angle, Matrix& hessian)const;

    };//end class T_Molecular_potential_energy_bond_angle_hessian_harmonic


    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_bond_angle_hessian_Urey_Bradley,
       
       Defines the Urey-Bradley hessian associated to a bond angle.,

       \details For some angles\, in addition to the standard bond
       stretching and angle bending\, this harmonic hessian account for
       the distance between the first and last particles of an angle.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as the class SBL::IO::T_Potential_energy_parameters

       }
    */
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_bond_angle_hessian_Urey_Bradley
    {

    public:

      typedef T_Molecular_potential_energy_bond_angle_hessian_Urey_Bradley<ConformationType, CovalentStructure,
									   PotentialEnergyParameters> Self;

      typedef ConformationType                               Conformation;
      typedef PotentialEnergyParameters          Potential_energy_parameters;

      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;

      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;

      typedef typename Conformation_traits::FT FT;

      typedef typename CovalentStructure::Bond_angle_rep Bond_angle_rep;

      typedef typename PotentialEnergyParameters::Unit_system_traits Unit_system_traits;

      typedef typename Unit_system_traits::Molar_energy_hessian_quantity Molar_energy_hessian_quantity;

    public:

      template <class Matrix>
      inline void operator()(const ConformationType& C, const CovalentStructure& S, const Bond_angle_rep& angle, Matrix& hessian)const;

    };//end class T_Molecular_potential_energy_bond_angle_hessian_Urey_Bradley

    //List of classes
    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_Lennard_Jones_hessian,
       
       Defines the standard hessian associated to the Lennard Jones contribution.,

       \details Defines the standard hessian associated to the Lennard Jones contribution.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as the class SBL::IO::T_Potential_energy_parameters

       }
    */
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_Lennard_Jones_hessian
    {

    public:

      typedef T_Molecular_potential_energy_Lennard_Jones_hessian<ConformationType, CovalentStructure,
								 PotentialEnergyParameters> Self;

      typedef ConformationType                   Conformation;

      typedef PotentialEnergyParameters          Potential_energy_parameters;
      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;

      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;

      typedef typename Conformation_traits::FT FT;

      typedef typename CovalentStructure::Particle_rep Particle_rep;

      typedef typename PotentialEnergyParameters::Unit_system_traits Unit_system_traits;

      typedef typename Unit_system_traits::Molar_energy_hessian_quantity Molar_energy_hessian_quantity;

    public:

      template <class Matrix>
      inline void operator()(const ConformationType& C, const CovalentStructure& S, const std::pair<Particle_rep, Particle_rep>& p, Matrix& hessian)const;

    };//end class T_Molecular_potential_energy_Lennard_Jones_hessian

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_electrostatic_hessian,
       
       Defines a standard hessian associated to the electrostatic contribution.,

       \details Defines a standard hessian associated to the electrostatic contribution.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as the class SBL::IO::T_Potential_energy_parameters

       }
    */
    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_electrostatic_hessian
    {

    public:

      typedef T_Molecular_potential_energy_electrostatic_hessian<ConformationType, CovalentStructure,
								 PotentialEnergyParameters> Self;

      typedef ConformationType                   Conformation;

      typedef PotentialEnergyParameters          Potential_energy_parameters;
      typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;

      typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;

      typedef typename Conformation_traits::FT FT;

      typedef typename CovalentStructure::Particle_rep Particle_rep;

      typedef typename PotentialEnergyParameters::Unit_system_traits Unit_system_traits;

      typedef typename Unit_system_traits::Molar_energy_hessian_quantity Molar_energy_hessian_quantity;

    public:

      template <class Matrix>
      inline void operator()(const ConformationType& C, const CovalentStructure& S, const std::pair<Particle_rep, Particle_rep>& p, Matrix& hessian)const;

    };//end class T_Molecular_potential_energy_electrostatic_hessian

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_hessian_contribution,
       
       Contribution of an energy hessian term to the potential energy hessian function.,

       \details It uses the Visitor for iterating over all interesting
       tuples of particles for computing the term given by Term.

       \tparam Visitor : model of a class defining the Iterator type\, the begin() and end() static methods for iterating over all interesting tuples of particles

       \tparam Term model of functor taking a tuple of particles as input and returning their contribution to the energy function for the given term.

       \tparam Terms With C++11\, it is possible to add different terms using the same visitor through the variadic template feature.

       }
    */
#ifndef BOOST_NO_CXX11_VARIADIC_TEMPLATES
    template <class Visitor, class Term, typename... Terms>
    class T_Molecular_potential_energy_hessian_contribution
    {

    public:

      typedef T_Molecular_potential_energy_hessian_contribution<Visitor, Term, Terms...> Self;

      typedef typename Term::Conformation                              Conformation;

      typedef typename Visitor::Covalent_structure                     Covalent_structure;

      typedef typename Term::Molar_energy_hessian_quantity            Molar_energy_hessian_quantity;

      typedef typename Term::FT                                        FT;

    public:

      template <class Matrix>
      inline void operator()(const Conformation& C, const Covalent_structure& S, Matrix& hessian)const;

    };//end class T_Molecular_potential_energy_contribution

    template <class Visitor, class Term>
    class T_Molecular_potential_energy_hessian_contribution<Visitor, Term>
    {

    public:

      typedef T_Molecular_potential_energy_hessian_contribution<Visitor, Term> Self;

      typedef typename Term::Conformation                              Conformation;

      typedef typename Visitor::Covalent_structure                     Covalent_structure;

      typedef typename Term::FT                                        FT;
      typedef typename Term::Molar_energy_hessian_quantity            Molar_energy_hessian_quantity;

    public:

      template <class Matrix>
      inline void operator()(const Conformation& C, const Covalent_structure& S, Matrix& hessian)const;

    };//end class T_Molecular_potential_energy_contribution
#else
    template <class Visitor, class Term>
    class T_Molecular_potential_energy_hessian_contribution
    {

    public:

      typedef T_Molecular_potential_energy_hessian_contribution<Visitor, Term> Self;

      typedef typename Term::Conformation                              Conformation;

      typedef typename Visitor::Covalent_structure                     Covalent_structure;

      typedef typename Term::FT                                        FT;
      typedef typename Term::Molar_energy_hessian_quantity            Molar_energy_hessian_quantity;

    public:

      template <class Matrix>
      inline void operator()(const Conformation& C, const Covalent_structure& S, Matrix& hessian)const;

    };//end class T_Molecular_potential_energy_contribution

#endif

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_hessian,
       
       Sum of the contributions of an energy hessian term to the potential energy hessian function.,

       \details Sum of the contributions of an energy hessian term to
       the potential energy hessian function.


       }
    */
#ifndef BOOST_NO_CXX11_VARIADIC_TEMPLATES
    template <class Contribution, typename... Contributions>
    class T_Molecular_potential_energy_hessian
    {

    public:

      typedef T_Molecular_potential_energy_hessian<Contribution, Contributions...> Self;

      typedef typename Contribution::Conformation Conformation;

      typedef typename Contribution::FT           FT;

      typedef typename Contribution::Covalent_structure Covalent_structure;

      typedef typename Contribution::Molar_energy_hessian_quantity            Molar_energy_hessian_quantity;

    public:

      template <class Matrix>
      inline void operator()(const Conformation& C, const Covalent_structure& S, Matrix& hessian)const;

    };//end class T_Molecular_potential_energy_contribution

    template <class Contribution>
    class T_Molecular_potential_energy_hessian<Contribution>
    {

    public:

      typedef T_Molecular_potential_energy_hessian<Contribution> Self;

      typedef typename Contribution::Conformation Conformation;

      typedef typename Contribution::FT           FT;

      typedef typename Contribution::Covalent_structure Covalent_structure;

      typedef typename Contribution::Molar_energy_hessian_quantity            Molar_energy_hessian_quantity;

    public:

      template <class Matrix>
      inline void operator()(const Conformation& C, const Covalent_structure& S, Matrix& hessian)const;

    };//end class T_Molecular_potential_energy_hessian
#endif

    /**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_numerical_hessian,
       
       Computes numerically the hessian of a potential energy function.,

       \details Given an epsilon value eps\, it computes the value
       (f(x+eps)- f(x))/eps for each coordinate x\, providing a naive
       numerical approximation of the hessian of f.
       }
    */
    template <class MolecularPotentialEnergy, class PotentialEnergyParameters>
    class T_Molecular_potential_energy_numerical_hessian
    {

    public:

      typedef T_Molecular_potential_energy_numerical_hessian<MolecularPotentialEnergy, PotentialEnergyParameters> Self;

      typedef typename MolecularPotentialEnergy::Conformation Conformation;

      typedef typename MolecularPotentialEnergy::FT           FT;

      typedef typename MolecularPotentialEnergy::Covalent_structure Covalent_structure;

      typedef typename PotentialEnergyParameters::Unit_system_traits::Molar_energy_quantity Molar_energy_quantity;

      typedef typename PotentialEnergyParameters::Unit_system_traits::Molar_energy_hessian_quantity Molar_energy_hessian_quantity;

    public:

      template <class Matrix>
      inline void operator()(const Conformation& C, const Covalent_structure& S, Matrix& hessian, const FT& epsilon = 0.00001)const;

    };//end class T_Molecular_potential_energy_numerical_hessian




    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    template <class Matrix>
    void
    T_Molecular_potential_energy_bond_length_hessian_harmonic<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Bond_rep& bond, Matrix& hessian)const
    {

      std::pair<typename CovalentStructure::Particle_rep, typename CovalentStructure::Particle_rep> p = S.get_particles(bond);
      std::array<int,2> indexes = {S.get_model_position(p.first),S.get_model_position(p.second)};

      auto k = PotentialEnergyParameters::Unit_system_traits::value(PotentialEnergyParameters::get_bond_length_force_constant(S, bond));
      auto d_eq = PotentialEnergyParameters::Unit_system_traits::value(PotentialEnergyParameters::get_equilibrium_bond_length(S, bond));

      FT xi = S.get_x(C, p.first);
      FT yi = S.get_y(C, p.first);
      FT zi = S.get_z(C, p.first);
      FT xj = S.get_x(C, p.second);
      FT yj = S.get_y(C, p.second);
      FT zj = S.get_z(C, p.second);

      auto inter42 = pow(-yi + yj, 2);
      auto inter41 = pow(yi - yj, 2);
      auto inter40 = pow(zi - zj, 2);
      auto inter39 = pow(-xi + xj, 2);
      auto inter38 = pow(xi - xj, 2);
      auto inter37 = pow(-zi + zj, 2);
      auto inter36 = inter37 + inter39 + inter42;
      auto inter35 = pow(inter36, -3.0L/2.0L);
      auto inter34 = 1.0/inter36;
      auto inter33 = pow(inter36, -1.0L/2.0L);
      auto inter32 = inter34*k*(xi - xj)*(zi - zj);
      auto inter31 = inter34*k*(-xi + xj)*(zi - zj);
      auto inter30 = inter34*k*(yi - yj)*(zi - zj);
      auto inter29 = inter34*k*(-yi + yj)*(-zi + zj);
      auto inter28 = inter34*k*(-yi + yj)*(yi - yj);
      auto inter27 = inter34*k*(-xi + xj)*(yi - yj);
      auto inter26 = -d_eq + sqrt(inter36);
      auto inter25 = inter34*k*(xi - xj)*(yi - yj);
      auto inter24 = inter34*k*(yi - yj)*(-zi + zj);
      auto inter23 = inter34*k*(-xi + xj)*(-zi + zj);
      auto inter22 = inter34*k*(xi - xj)*(-zi + zj);
      auto inter21 = inter34*k*(-yi + yj)*(zi - zj);
      auto inter20 = inter34*k*(xi - xj)*(-yi + yj);
      auto inter19 = inter34*k*(-xi + xj)*(-yi + yj);
      auto inter18 = inter34*k*(-xi + xj)*(xi - xj);
      auto inter17 = inter34*k*(-zi + zj)*(zi - zj);
      auto inter16 = inter26*inter35*k*(-xi + xj)*(xi - xj);
      auto inter15 = inter26*inter35*k*(xi - xj)*(-zi + zj);
      auto inter14 = -inter26*inter33*k;
      auto inter13 = inter26*inter35*k*(yi - yj)*(-zi + zj);
      auto inter12 = inter26*inter35*k*(-zi + zj)*(zi - zj);
      auto inter11 = inter26*inter35*k*(-yi + yj)*(-zi + zj);
      auto inter10 = inter26*inter35*k*(-yi + yj)*(zi - zj);
      auto inter9 = inter26*inter35*k*(yi - yj)*(zi - zj);
      auto inter8 = inter26*inter35*k*(-xi + xj)*(-yi + yj);
      auto inter7 = inter26*inter35*k*(xi - xj)*(zi - zj);
      auto inter6 = inter26*inter33*k;
      auto inter5 = inter26*inter35*k*(-xi + xj)*(yi - yj);
      auto inter4 = inter26*inter35*k*(xi - xj)*(yi - yj);
      auto inter3 = inter26*inter35*k*(-xi + xj)*(zi - zj);
      auto inter2 = inter26*inter35*k*(-xi + xj)*(-zi + zj);
      auto inter1 = inter26*inter35*k*(xi - xj)*(-yi + yj);
      auto inter0 = inter26*inter35*k*(-yi + yj)*(yi - yj);


      hessian.at(3*indexes[0]+0,3*indexes[0]+0) += inter16 + inter34*inter38*k + inter6;
      hessian.at(3*indexes[0]+0,3*indexes[0]+1) += inter1 + inter25;
      hessian.at(3*indexes[0]+0,3*indexes[0]+2) += inter15 + inter32;
      hessian.at(3*indexes[0]+1,3*indexes[0]+0) += inter25 + inter5;
      hessian.at(3*indexes[0]+1,3*indexes[0]+1) += inter0 + inter34*inter41*k + inter6;
      hessian.at(3*indexes[0]+1,3*indexes[0]+2) += inter13 + inter30;
      hessian.at(3*indexes[0]+2,3*indexes[0]+0) += inter3 + inter32;
      hessian.at(3*indexes[0]+2,3*indexes[0]+1) += inter10 + inter30;
      hessian.at(3*indexes[0]+2,3*indexes[0]+2) += inter12 + inter34*inter40*k + inter6;
      hessian.at(3*indexes[0]+0,3*indexes[1]+0) += inter14 + inter18 + inter26*inter35*inter38*k;
      hessian.at(3*indexes[0]+0,3*indexes[1]+1) += inter20 + inter4;
      hessian.at(3*indexes[0]+0,3*indexes[1]+2) += inter22 + inter7;
      hessian.at(3*indexes[0]+1,3*indexes[1]+0) += inter27 + inter4;
      hessian.at(3*indexes[0]+1,3*indexes[1]+1) += inter14 + inter26*inter35*inter41*k + inter28;
      hessian.at(3*indexes[0]+1,3*indexes[1]+2) += inter24 + inter9;
      hessian.at(3*indexes[0]+2,3*indexes[1]+0) += inter31 + inter7;
      hessian.at(3*indexes[0]+2,3*indexes[1]+1) += inter21 + inter9;
      hessian.at(3*indexes[0]+2,3*indexes[1]+2) += inter14 + inter17 + inter26*inter35*inter40*k;
      hessian.at(3*indexes[1]+0,3*indexes[0]+0) += inter14 + inter18 + inter26*inter35*inter39*k;
      hessian.at(3*indexes[1]+0,3*indexes[0]+1) += inter27 + inter8;
      hessian.at(3*indexes[1]+0,3*indexes[0]+2) += inter2 + inter31;
      hessian.at(3*indexes[1]+1,3*indexes[0]+0) += inter20 + inter8;
      hessian.at(3*indexes[1]+1,3*indexes[0]+1) += inter14 + inter26*inter35*inter42*k + inter28;
      hessian.at(3*indexes[1]+1,3*indexes[0]+2) += inter11 + inter21;
      hessian.at(3*indexes[1]+2,3*indexes[0]+0) += inter2 + inter22;
      hessian.at(3*indexes[1]+2,3*indexes[0]+1) += inter11 + inter24;
      hessian.at(3*indexes[1]+2,3*indexes[0]+2) += inter14 + inter17 + inter26*inter35*inter37*k;
      hessian.at(3*indexes[1]+0,3*indexes[1]+0) += inter16 + inter34*inter39*k + inter6;
      hessian.at(3*indexes[1]+0,3*indexes[1]+1) += inter19 + inter5;
      hessian.at(3*indexes[1]+0,3*indexes[1]+2) += inter23 + inter3;
      hessian.at(3*indexes[1]+1,3*indexes[1]+0) += inter1 + inter19;
      hessian.at(3*indexes[1]+1,3*indexes[1]+1) += inter0 + inter34*inter42*k + inter6;
      hessian.at(3*indexes[1]+1,3*indexes[1]+2) += inter10 + inter29;
      hessian.at(3*indexes[1]+2,3*indexes[1]+0) += inter15 + inter23;
      hessian.at(3*indexes[1]+2,3*indexes[1]+1) += inter13 + inter29;
      hessian.at(3*indexes[1]+2,3*indexes[1]+2) += inter12 + inter34*inter37*k + inter6;
    }

    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    template <class Matrix>
    void
    T_Molecular_potential_energy_bond_angle_hessian_harmonic<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Bond_angle_rep& angle, Matrix& hessian)const
    {

      typename CovalentStructure::Particle_rep p = S.get_particle_rep(angle, 0);
      typename CovalentStructure::Particle_rep q = S.get_particle_rep(angle, 1);
      typename CovalentStructure::Particle_rep r = S.get_particle_rep(angle, 2);

      std::array<int,3> indexes = {S.get_model_position(p),S.get_model_position(q),S.get_model_position(r)};

      auto k_angle = PotentialEnergyParameters::Unit_system_traits::value(PotentialEnergyParameters::get_bond_angle_force_constant(S,angle));
      auto theta0 = PotentialEnergyParameters::Unit_system_traits::value(PotentialEnergyParameters::get_equilibrium_bond_angle(S,angle));

      FT xi = S.get_x(C, p);
      FT yi = S.get_y(C, p);
      FT zi = S.get_z(C, p);
      FT xj = S.get_x(C, q);
      FT yj = S.get_y(C, q);
      FT zj = S.get_z(C, q);
      FT xk = S.get_x(C, r);
      FT yk = S.get_y(C, r);
      FT zk = S.get_z(C, r);

      auto inter190 = pow(-xj + xk, 2);
      auto inter189 = pow(-zj + zk, 2);
      auto inter188 = pow(zi - zj, 2);
      auto inter187 = pow(yi - yj, 2);
      auto inter186 = pow(xi - xj, 2);
      auto inter185 = pow(-yj + yk, 2);
      auto inter184 = (xi - xj)*(-xj + xk) + (yi - yj)*(-yj + yk) + (zi - zj)*(-zj + zk);
      auto inter183 = inter186 + inter187 + inter188;
      auto inter182 = inter185 + inter189 + inter190;
      auto inter181 = 1.0/inter182;
      auto inter180 = pow(inter183, -1.0L/2.0L);
      auto inter179 = pow(inter183, -5.0L/2.0L);
      auto inter178 = pow(inter184, 2);
      auto inter177 = 1.0/inter183;
      auto inter176 = pow(inter182, -3.0L/2.0L);
      auto inter175 = pow(inter182, -1.0L/2.0L);
      auto inter174 = pow(inter182, -5.0L/2.0L);
      auto inter173 = pow(inter183, -2);
      auto inter172 = pow(inter182, -2);
      auto inter171 = pow(inter183, -3.0L/2.0L);
      auto inter170 = inter176*inter180*(-yj + yk)*(-xi + 2*xj - xk);
      auto inter169 = -inter171*inter175*inter184;
      auto inter168 = inter176*inter180*(-xj + xk)*(-zi + 2*zj - zk);
      auto inter167 = inter176*inter180*(zj - zk)*(-yi + 2*yj - yk);
      auto inter166 = inter171*inter175*(xi - xj)*(-zi + 2*zj - zk);
      auto inter165 = inter171*inter176*inter184*(-xi + xj)*(-xj + xk);
      auto inter164 = inter171*inter176*inter184*(yi - yj)*(zj - zk);
      auto inter163 = -inter176*inter180*inter184;
      auto inter162 = inter176*inter180*(yj - yk)*(-xi + 2*xj - xk);
      auto inter161 = inter171*inter175*(-xj + xk)*(-yi + yj);
      auto inter160 = inter171*inter175*(yi - yj)*(-zj + zk);
      auto inter159 = inter171*inter176*inter184*(-yi + yj)*(-yj + yk);
      auto inter158 = inter171*inter176*inter184*(yj - yk)*(zi - zj);
      auto inter157 = inter171*inter175*(xi - xj)*(zi - zj);
      auto inter156 = inter171*inter175*(zi - zj)*(-yi + 2*yj - yk);
      auto inter155 = inter176*inter180*(zj - zk)*(-xi + 2*xj - xk);
      auto inter154 = inter171*inter176*inter184*(yi - yj)*(-zj + zk);
      auto inter153 = inter176*inter180*(xj - xk)*(-zi + 2*zj - zk);
      auto inter152 = inter171*inter175*(xi - xj)*(-zj + zk);
      auto inter151 = inter176*inter180*(-xj + xk)*(-yi + 2*yj - yk);
      auto inter150 = inter176*inter180*(yj - yk)*(zi - zj);
      auto inter149 = inter171*inter175*(-yi + yj)*(-xi + 2*xj - xk);
      auto inter148 = inter171*inter175*(xi - xj)*(-yi + 2*yj - yk);
      auto inter147 = inter171*inter176*inter184*(-yj + yk)*(-zi + zj);
      auto inter146 = inter171*inter175*inter187;
      auto inter145 = inter171*inter175*(zi - zj)*(-zj + zk);
      auto inter144 = inter176*inter180*(-xj + xk)*(-zj + zk);
      auto inter143 = inter176*inter180*inter185;
      auto inter142 = inter171*inter175*(-zi + zj)*(-zi + 2*zj - zk);
      auto inter141 = inter171*inter176*inter184*(xi - xj)*(-zj + zk);
      auto inter140 = inter176*inter180*(-zj + zk)*(-xi + 2*xj - xk);
      auto inter139 = inter176*inter180*(-yj + yk)*(-zi + 2*zj - zk);
      auto inter138 = inter171*inter176*inter184*(xi - xj)*(zj - zk);
      auto inter137 = inter176*inter180*(yi - yj)*(zj - zk);
      auto inter136 = inter176*inter180*(xi - xj)*(yj - yk);
      auto inter135 = inter171*inter176*inter184*(-xi + xj)*(-yj + yk);
      auto inter134 = inter176*inter180*(-yj + yk)*(-zj + zk);
      auto inter133 = inter176*inter180*(yi - yj)*(-zj + zk);
      auto inter132 = inter176*inter180*(xi - xj)*(-xj + xk);
      auto inter131 = inter171*inter175*(-zi + zj)*(-yi + 2*yj - yk);
      auto inter130 = inter171*inter176*inter184*(xi - xj)*(yj - yk);
      auto inter129 = inter171*inter175*inter186;
      auto inter128 = inter176*inter180*(yj - yk)*(-zi + 2*zj - zk);
      auto inter127 = inter171*inter175*(-xi + xj)*(-yj + yk);
      auto inter126 = inter171*inter175*(-yi + yj)*(-zj + zk);
      auto inter125 = inter171*inter176*inter184*(xj - xk)*(yi - yj);
      auto inter124 = inter171*inter175*(-xj + xk)*(zi - zj);
      auto inter123 = inter176*inter180*(zj - zk)*(-zi + 2*zj - zk);
      auto inter122 = inter176*inter180*(xj - xk)*(-yi + 2*yj - yk);
      auto inter121 = inter171*inter175*(-xi + xj)*(-xi + 2*xj - xk);
      auto inter120 = inter171*inter176*inter184*(xi - xj)*(xj - xk);
      auto inter119 = inter176*inter180*inter184;
      auto inter118 = inter171*inter176*inter184*(zi - zj)*(zj - zk);
      auto inter117 = inter176*inter180*inter190;
      auto inter116 = inter171*inter175*(-xj + xk)*(yi - yj);
      auto inter115 = inter171*inter176*inter184*(-yi + yj)*(-zj + zk);
      auto inter114 = inter171*inter175*(xi - xj)*(-xj + xk);
      auto inter113 = inter171*inter176*inter184*(yi - yj)*(yj - yk);
      auto inter112 = inter171*inter175*(yi - yj)*(-zi + 2*zj - zk);
      auto inter111 = inter176*inter180*(xj - xk)*(-xi + 2*xj - xk);
      auto inter110 = inter176*inter180*(xj - xk)*(zi - zj);
      auto inter109 = inter171*inter176*inter184*(-xj + xk)*(yi - yj);
      auto inter108 = inter171*inter176*inter184*(-zi + zj)*(-zj + zk);
      auto inter107 = inter171*inter175*(yi - yj)*(zi - zj);
      auto inter106 = inter171*inter175*inter184;
      auto inter105 = inter171*inter176*inter184*(xj - xk)*(zi - zj);
      auto inter104 = inter176*inter180*(xj - xk)*(yi - yj);
      auto inter103 = inter171*inter175*(-zi + zj)*(-xi + 2*xj - xk);
      auto inter102 = inter171*inter175*(yi - yj)*(-yj + yk);
      auto inter101 = inter171*inter176*inter184*(-xj + xk)*(-yi + yj);
      auto inter100 = inter171*inter175*(-xi + xj)*(-yi + 2*yj - yk);
      auto inter99 = inter175*inter180;
      auto inter98 = inter176*inter180*(zi - zj)*(-zj + zk);
      auto inter97 = inter171*inter175*(xi - xj)*(-yj + yk);
      auto inter96 = inter171*inter175*(yi - yj)*(-xi + 2*xj - xk);
      auto inter95 = inter176*inter180*(-zj + zk)*(-yi + 2*yj - yk);
      auto inter94 = inter176*inter180*(-xj + xk)*(zi - zj);
      auto inter93 = inter171*inter175*(xi - xj)*(yi - yj);
      auto inter92 = inter171*inter176*inter184*(-xj + xk)*(zi - zj);
      auto inter91 = inter171*inter175*(-xj + xk)*(-zi + zj);
      auto inter90 = inter176*inter180*(yi - yj)*(-yj + yk);
      auto inter89 = inter171*inter175*(-yi + yj)*(-zi + 2*zj - zk);
      auto inter88 = -inter175*inter180;
      auto inter87 = inter171*inter176*inter184*(-yj + yk)*(zi - zj);
      auto inter86 = inter171*inter175*(-xi + xj)*(-zi + 2*zj - zk);
      auto inter85 = inter176*inter180*inter189;
      auto inter84 = inter171*inter176*inter184*(-xj + xk)*(-zi + zj);
      auto inter83 = inter171*inter175*(-xi + xj)*(-zj + zk);
      auto inter82 = inter171*inter176*inter184*(xi - xj)*(-yj + yk);
      auto inter81 = inter176*inter180*(xi - xj)*(-yj + yk);
      auto inter80 = 2*inter175*inter180;
      auto inter79 = inter171*inter175*(-yj + yk)*(zi - zj);
      auto inter78 = inter176*inter180*(-yj + yk)*(zi - zj);
      auto inter77 = inter171*inter175*inter188;
      auto inter76 = inter171*inter175*(-yj + yk)*(-zi + zj);
      auto inter75 = inter171*inter175*(zi - zj)*(-xi + 2*xj - xk);
      auto inter74 = inter176*inter180*(xi - xj)*(zj - zk);
      auto inter73 = inter171*inter176*inter184*(-xi + xj)*(-zj + zk);
      auto inter72 = inter176*inter180*(-xj + xk)*(-yj + yk);
      auto inter71 = inter176*inter180*(xi - xj)*(-zj + zk);
      auto inter70 = inter176*inter180*(-xj + xk)*(yi - yj);
      auto inter69 = inter176*inter180*(yj - yk)*(-yi + 2*yj - yk);
      auto inter68 = inter171*inter175*(-yi + yj)*(-yi + 2*yj - yk);
      auto inter67 = inter171*inter175*inter184*(-xi + xj) + inter175*inter180*(-xj + xk);
      auto inter66 = inter175*inter180*(yi - yj) + inter176*inter180*inter184*(yj - yk);
      auto inter65 = inter171*inter175*inter184*(-zi + zj) + inter175*inter180*(-zj + zk);
      auto inter64 = inter171*inter175*inter184*(xi - xj) + inter175*inter180*(-xi + 2*xj - xk) + inter176*inter180*inter184*(-xj + xk);
      auto inter63 = inter175*inter180*(xi - xj) + inter176*inter180*inter184*(xj - xk);
      auto inter62 = (1.0L/2.0L)*inter172*inter177*inter178*(-2*yj + 2*yk) + (1.0L/2.0L)*inter173*inter178*inter181*(2*yi - 2*yj) + (1.0L/2.0L)*inter177*inter181*inter184*(-2*yi + 4*yj - 2*yk);
      auto inter61 = (1.0L/2.0L)*inter172*inter177*inter178*(2*xj - 2*xk) + (1.0L/2.0L)*inter177*inter181*inter184*(2*xi - 2*xj);
      auto inter60 = (1.0L/2.0L)*inter172*inter177*inter178*(-2*zj + 2*zk) + (1.0L/2.0L)*inter173*inter178*inter181*(2*zi - 2*zj) + (1.0L/2.0L)*inter177*inter181*inter184*(-2*zi + 4*zj - 2*zk);
      auto inter59 = inter171*inter175*inter184*(-yi + yj) + inter175*inter180*(-yj + yk);
      auto inter58 = (1.0L/2.0L)*inter172*inter177*inter178*(-2*xj + 2*xk) + (1.0L/2.0L)*inter173*inter178*inter181*(2*xi - 2*xj) + (1.0L/2.0L)*inter177*inter181*inter184*(-2*xi + 4*xj - 2*xk);
      auto inter57 = (1.0L/2.0L)*inter172*inter177*inter178*(2*zj - 2*zk) + (1.0L/2.0L)*inter177*inter181*inter184*(2*zi - 2*zj);
      auto inter56 = (1.0L/2.0L)*inter173*inter178*inter181*(-2*yi + 2*yj) + (1.0L/2.0L)*inter177*inter181*inter184*(-2*yj + 2*yk);
      auto inter55 = inter171*inter175*inter184*(zi - zj) + inter175*inter180*(-zi + 2*zj - zk) + inter176*inter180*inter184*(-zj + zk);
      auto inter54 = inter175*inter180*(zi - zj) + inter176*inter180*inter184*(zj - zk);
      auto inter53 = (1.0L/2.0L)*inter172*inter177*inter178*(2*yj - 2*yk) + (1.0L/2.0L)*inter177*inter181*inter184*(2*yi - 2*yj);
      auto inter52 = inter171*inter175*inter184*(yi - yj) + inter175*inter180*(-yi + 2*yj - yk) + inter176*inter180*inter184*(-yj + yk);
      auto inter51 = (1.0L/2.0L)*inter173*inter178*inter181*(-2*zi + 2*zj) + (1.0L/2.0L)*inter177*inter181*inter184*(-2*zj + 2*zk);
      auto inter50 = -inter177*inter178*inter181 + 1;
      auto inter49 = (1.0L/2.0L)*inter173*inter178*inter181*(-2*xi + 2*xj) + (1.0L/2.0L)*inter177*inter181*inter184*(-2*xj + 2*xk);
      auto inter48 = 1.0/inter50;
      auto inter47 = pow(inter50, -1.0L/2.0L);
      auto inter46 = -theta0 + acos(inter175*inter180*inter184);
      auto inter45 = pow(inter50, -3.0L/2.0L);
      auto inter44 = inter48*inter52*inter67*k_angle;
      auto inter43 = -inter46*inter47*k_angle*(inter171*inter175*(-xi + xj)*(yi - yj) + inter171*inter176*inter184*(-xi + xj)*(yj - yk) + inter176*inter180*(-xj + xk)*(yj - yk));
      auto inter42 = inter48*inter54*inter66*k_angle;
      auto inter41 = inter48*inter52*inter65*k_angle;
      auto inter40 = inter48*inter55*inter59*k_angle;
      auto inter39 = inter48*inter63*inter66*k_angle;
      auto inter38 = inter48*inter59*inter63*k_angle;
      auto inter37 = -inter46*inter47*k_angle*(inter171*inter175*(-yi + yj)*(yi - yj) + inter171*inter176*inter184*(-yi + yj)*(yj - yk) + inter176*inter180*(-yj + yk)*(yj - yk) + inter99);
      auto inter36 = inter48*inter55*inter63*k_angle;
      auto inter35 = inter48*inter55*inter64*k_angle;
      auto inter34 = inter48*inter52*inter54*k_angle;
      auto inter33 = inter48*inter59*inter65*k_angle;
      auto inter32 = inter48*inter54*inter67*k_angle;
      auto inter31 = inter48*inter52*inter66*k_angle;
      auto inter30 = -inter46*inter47*k_angle*(inter171*inter175*(xi - xj)*(-yi + yj) + inter171*inter176*inter184*(xj - xk)*(-yi + yj) + inter176*inter180*(xj - xk)*(-yj + yk));
      auto inter29 = -inter46*inter47*k_angle*(inter171*inter175*(yi - yj)*(-zi + zj) + inter171*inter176*inter184*(yj - yk)*(-zi + zj) + inter176*inter180*(yj - yk)*(-zj + zk));
      auto inter28 = inter48*inter63*inter67*k_angle;
      auto inter27 = -inter46*inter47*k_angle*(inter171*inter175*(-yi + yj)*(zi - zj) + inter171*inter176*inter184*(-yi + yj)*(zj - zk) + inter176*inter180*(-yj + yk)*(zj - zk));
      auto inter26 = -inter46*inter47*k_angle*(inter171*inter175*(-zi + zj)*(zi - zj) + inter171*inter176*inter184*(-zi + zj)*(zj - zk) + inter176*inter180*(-zj + zk)*(zj - zk) + inter99);
      auto inter25 = inter48*inter64*inter65*k_angle;
      auto inter24 = inter48*inter63*inter64*k_angle;
      auto inter23 = -inter46*inter47*k_angle*(inter171*inter175*(-xi + xj)*(xi - xj) + inter171*inter176*inter184*(-xi + xj)*(xj - xk) + inter176*inter180*(-xj + xk)*(xj - xk) + inter99);
      auto inter22 = inter48*inter64*inter67*k_angle;
      auto inter21 = -inter46*inter47*k_angle*(inter171*inter175*(xi - xj)*(-zi + zj) + inter171*inter176*inter184*(xj - xk)*(-zi + zj) + inter176*inter180*(xj - xk)*(-zj + zk));
      auto inter20 = inter48*inter64*inter66*k_angle;
      auto inter19 = inter48*inter54*inter65*k_angle;
      auto inter18 = inter48*inter52*inter55*k_angle;
      auto inter17 = inter48*inter55*inter66*k_angle;
      auto inter16 = inter48*inter54*inter63*k_angle;
      auto inter15 = -inter46*inter47*k_angle*(inter171*inter175*(-xi + xj)*(zi - zj) + inter171*inter176*inter184*(-xi + xj)*(zj - zk) + inter176*inter180*(-xj + xk)*(zj - zk));
      auto inter14 = inter48*inter52*inter64*k_angle;
      auto inter13 = inter48*inter66*inter67*k_angle;
      auto inter12 = inter48*inter59*inter67*k_angle;
      auto inter11 = inter48*inter59*inter66*k_angle;
      auto inter10 = inter48*inter52*inter59*k_angle;
      auto inter9 = inter48*inter59*inter64*k_angle;
      auto inter8 = inter48*inter52*inter63*k_angle;
      auto inter7 = inter48*inter55*inter67*k_angle;
      auto inter6 = inter48*inter54*inter55*k_angle;
      auto inter5 = inter48*inter54*inter64*k_angle;
      auto inter4 = inter48*inter55*inter65*k_angle;
      auto inter3 = inter48*inter65*inter66*k_angle;
      auto inter2 = inter48*inter63*inter65*k_angle;
      auto inter1 = inter48*inter65*inter67*k_angle;
      auto inter0 = inter48*inter54*inter59*k_angle;


      hessian.at(3*indexes[0]+0,3*indexes[0]+0) += -inter45*inter46*inter49*inter67*k_angle - inter46*inter47*k_angle*(inter169 + 2*inter171*inter175*(-xi + xj)*(-xj + xk) + inter175*inter179*inter184*(-3*xi + 3*xj)*(-xi + xj)) + inter48*pow(inter67, 2)*k_angle;
      hessian.at(3*indexes[0]+0,3*indexes[0]+1) += inter12 - inter45*inter46*inter56*inter67*k_angle - inter46*inter47*k_angle*(inter127 + inter161 + inter175*inter179*inter184*(-xi + xj)*(-3*yi + 3*yj));
      hessian.at(3*indexes[0]+0,3*indexes[0]+2) += inter1 - inter45*inter46*inter51*inter67*k_angle - inter46*inter47*k_angle*(inter175*inter179*inter184*(-xi + xj)*(-3*zi + 3*zj) + inter83 + inter91);
      hessian.at(3*indexes[0]+1,3*indexes[0]+0) += inter12 - inter45*inter46*inter49*inter59*k_angle - inter46*inter47*k_angle*(inter127 + inter161 + inter175*inter179*inter184*(-3*xi + 3*xj)*(-yi + yj));
      hessian.at(3*indexes[0]+1,3*indexes[0]+1) += -inter45*inter46*inter56*inter59*k_angle - inter46*inter47*k_angle*(inter169 + 2*inter171*inter175*(-yi + yj)*(-yj + yk) + inter175*inter179*inter184*(-3*yi + 3*yj)*(-yi + yj)) + inter48*pow(inter59, 2)*k_angle;
      hessian.at(3*indexes[0]+1,3*indexes[0]+2) += inter33 - inter45*inter46*inter51*inter59*k_angle - inter46*inter47*k_angle*(inter126 + inter175*inter179*inter184*(-yi + yj)*(-3*zi + 3*zj) + inter76);
      hessian.at(3*indexes[0]+2,3*indexes[0]+0) += inter1 - inter45*inter46*inter49*inter65*k_angle - inter46*inter47*k_angle*(inter175*inter179*inter184*(-3*xi + 3*xj)*(-zi + zj) + inter83 + inter91);
      hessian.at(3*indexes[0]+2,3*indexes[0]+1) += inter33 - inter45*inter46*inter56*inter65*k_angle - inter46*inter47*k_angle*(inter126 + inter175*inter179*inter184*(-3*yi + 3*yj)*(-zi + zj) + inter76);
      hessian.at(3*indexes[0]+2,3*indexes[0]+2) += -inter45*inter46*inter51*inter65*k_angle - inter46*inter47*k_angle*(inter169 + 2*inter171*inter175*(-zi + zj)*(-zj + zk) + inter175*inter179*inter184*(-3*zi + 3*zj)*(-zi + zj)) + inter48*pow(inter65, 2)*k_angle;
      hessian.at(3*indexes[0]+0,3*indexes[1]+0) += inter22 - inter45*inter46*inter58*inter67*k_angle - inter46*inter47*k_angle*(inter106 + inter114 + inter117 + inter121 + inter165 + inter175*inter179*inter184*(-xi + xj)*(3*xi - 3*xj) + inter88);
      hessian.at(3*indexes[0]+0,3*indexes[1]+1) += inter44 - inter45*inter46*inter62*inter67*k_angle - inter46*inter47*k_angle*(inter100 + inter116 + inter135 + inter175*inter179*inter184*(-xi + xj)*(3*yi - 3*yj) + inter72);
      hessian.at(3*indexes[0]+0,3*indexes[1]+2) += -inter45*inter46*inter60*inter67*k_angle - inter46*inter47*k_angle*(inter124 + inter144 + inter175*inter179*inter184*(-xi + xj)*(3*zi - 3*zj) + inter73 + inter86) + inter7;
      hessian.at(3*indexes[0]+1,3*indexes[1]+0) += -inter45*inter46*inter58*inter59*k_angle - inter46*inter47*k_angle*(inter101 + inter149 + inter175*inter179*inter184*(3*xi - 3*xj)*(-yi + yj) + inter72 + inter97) + inter9;
      hessian.at(3*indexes[0]+1,3*indexes[1]+1) += inter10 - inter45*inter46*inter59*inter62*k_angle - inter46*inter47*k_angle*(inter102 + inter106 + inter143 + inter159 + inter175*inter179*inter184*(-yi + yj)*(3*yi - 3*yj) + inter68 + inter88);
      hessian.at(3*indexes[0]+1,3*indexes[1]+2) += inter40 - inter45*inter46*inter59*inter60*k_angle - inter46*inter47*k_angle*(inter115 + inter134 + inter175*inter179*inter184*(-yi + yj)*(3*zi - 3*zj) + inter79 + inter89);
      hessian.at(3*indexes[0]+2,3*indexes[1]+0) += inter25 - inter45*inter46*inter58*inter65*k_angle - inter46*inter47*k_angle*(inter103 + inter144 + inter152 + inter175*inter179*inter184*(3*xi - 3*xj)*(-zi + zj) + inter84);
      hessian.at(3*indexes[0]+2,3*indexes[1]+1) += inter41 - inter45*inter46*inter62*inter65*k_angle - inter46*inter47*k_angle*(inter131 + inter134 + inter147 + inter160 + inter175*inter179*inter184*(3*yi - 3*yj)*(-zi + zj));
      hessian.at(3*indexes[0]+2,3*indexes[1]+2) += inter4 - inter45*inter46*inter60*inter65*k_angle - inter46*inter47*k_angle*(inter106 + inter108 + inter142 + inter145 + inter175*inter179*inter184*(-zi + zj)*(3*zi - 3*zj) + inter85 + inter88);
      hessian.at(3*indexes[0]+0,3*indexes[2]+0) += inter23 + inter28 - inter45*inter46*inter61*inter67*k_angle;
      hessian.at(3*indexes[0]+0,3*indexes[2]+1) += inter13 + inter43 - inter45*inter46*inter53*inter67*k_angle;
      hessian.at(3*indexes[0]+0,3*indexes[2]+2) += inter15 + inter32 - inter45*inter46*inter57*inter67*k_angle;
      hessian.at(3*indexes[0]+1,3*indexes[2]+0) += inter30 + inter38 - inter45*inter46*inter59*inter61*k_angle;
      hessian.at(3*indexes[0]+1,3*indexes[2]+1) += inter11 + inter37 - inter45*inter46*inter53*inter59*k_angle;
      hessian.at(3*indexes[0]+1,3*indexes[2]+2) += inter0 + inter27 - inter45*inter46*inter57*inter59*k_angle;
      hessian.at(3*indexes[0]+2,3*indexes[2]+0) += inter2 + inter21 - inter45*inter46*inter61*inter65*k_angle;
      hessian.at(3*indexes[0]+2,3*indexes[2]+1) += inter29 + inter3 - inter45*inter46*inter53*inter65*k_angle;
      hessian.at(3*indexes[0]+2,3*indexes[2]+2) += inter19 + inter26 - inter45*inter46*inter57*inter65*k_angle;
      hessian.at(3*indexes[1]+0,3*indexes[0]+0) += inter22 - inter45*inter46*inter49*inter64*k_angle - inter46*inter47*k_angle*(inter106 + inter114 + inter117 + inter121 + inter165 + inter175*inter179*inter184*(-3*xi + 3*xj)*(xi - xj) + inter88);
      hessian.at(3*indexes[1]+0,3*indexes[0]+1) += -inter45*inter46*inter56*inter64*k_angle - inter46*inter47*k_angle*(inter101 + inter149 + inter175*inter179*inter184*(xi - xj)*(-3*yi + 3*yj) + inter72 + inter97) + inter9;
      hessian.at(3*indexes[1]+0,3*indexes[0]+2) += inter25 - inter45*inter46*inter51*inter64*k_angle - inter46*inter47*k_angle*(inter103 + inter144 + inter152 + inter175*inter179*inter184*(xi - xj)*(-3*zi + 3*zj) + inter84);
      hessian.at(3*indexes[1]+1,3*indexes[0]+0) += inter44 - inter45*inter46*inter49*inter52*k_angle - inter46*inter47*k_angle*(inter100 + inter116 + inter135 + inter175*inter179*inter184*(-3*xi + 3*xj)*(yi - yj) + inter72);
      hessian.at(3*indexes[1]+1,3*indexes[0]+1) += inter10 - inter45*inter46*inter52*inter56*k_angle - inter46*inter47*k_angle*(inter102 + inter106 + inter143 + inter159 + inter175*inter179*inter184*(-3*yi + 3*yj)*(yi - yj) + inter68 + inter88);
      hessian.at(3*indexes[1]+1,3*indexes[0]+2) += inter41 - inter45*inter46*inter51*inter52*k_angle - inter46*inter47*k_angle*(inter131 + inter134 + inter147 + inter160 + inter175*inter179*inter184*(yi - yj)*(-3*zi + 3*zj));
      hessian.at(3*indexes[1]+2,3*indexes[0]+0) += -inter45*inter46*inter49*inter55*k_angle - inter46*inter47*k_angle*(inter124 + inter144 + inter175*inter179*inter184*(-3*xi + 3*xj)*(zi - zj) + inter73 + inter86) + inter7;
      hessian.at(3*indexes[1]+2,3*indexes[0]+1) += inter40 - inter45*inter46*inter55*inter56*k_angle - inter46*inter47*k_angle*(inter115 + inter134 + inter175*inter179*inter184*(-3*yi + 3*yj)*(zi - zj) + inter79 + inter89);
      hessian.at(3*indexes[1]+2,3*indexes[0]+2) += inter4 - inter45*inter46*inter51*inter55*k_angle - inter46*inter47*k_angle*(inter106 + inter108 + inter142 + inter145 + inter175*inter179*inter184*(-3*zi + 3*zj)*(zi - zj) + inter85 + inter88);
      hessian.at(3*indexes[1]+0,3*indexes[1]+0) += -inter45*inter46*inter58*inter64*k_angle - inter46*inter47*k_angle*(inter163 + inter169 + 2*inter171*inter175*(xi - xj)*(-xi + 2*xj - xk) + 2*inter171*inter176*inter184*(xi - xj)*(-xj + xk) + inter174*inter180*inter184*(-3*xj + 3*xk)*(-xj + xk) + inter175*inter179*inter184*(xi - xj)*(3*xi - 3*xj) + 2*inter176*inter180*(-xj + xk)*(-xi + 2*xj - xk) + inter80) + inter48*pow(inter64, 2)*k_angle;
      hessian.at(3*indexes[1]+0,3*indexes[1]+1) += inter14 - inter45*inter46*inter62*inter64*k_angle - inter46*inter47*k_angle*(inter109 + inter148 + inter151 + inter170 + inter174*inter180*inter184*(-xj + xk)*(-3*yj + 3*yk) + inter175*inter179*inter184*(xi - xj)*(3*yi - 3*yj) + inter82 + inter96);
      hessian.at(3*indexes[1]+0,3*indexes[1]+2) += inter35 - inter45*inter46*inter60*inter64*k_angle - inter46*inter47*k_angle*(inter140 + inter141 + inter166 + inter168 + inter174*inter180*inter184*(-xj + xk)*(-3*zj + 3*zk) + inter175*inter179*inter184*(xi - xj)*(3*zi - 3*zj) + inter75 + inter92);
      hessian.at(3*indexes[1]+1,3*indexes[1]+0) += inter14 - inter45*inter46*inter52*inter58*k_angle - inter46*inter47*k_angle*(inter109 + inter148 + inter151 + inter170 + inter174*inter180*inter184*(-3*xj + 3*xk)*(-yj + yk) + inter175*inter179*inter184*(3*xi - 3*xj)*(yi - yj) + inter82 + inter96);
      hessian.at(3*indexes[1]+1,3*indexes[1]+1) += -inter45*inter46*inter52*inter62*k_angle - inter46*inter47*k_angle*(inter163 + inter169 + 2*inter171*inter175*(yi - yj)*(-yi + 2*yj - yk) + 2*inter171*inter176*inter184*(yi - yj)*(-yj + yk) + inter174*inter180*inter184*(-3*yj + 3*yk)*(-yj + yk) + inter175*inter179*inter184*(yi - yj)*(3*yi - 3*yj) + 2*inter176*inter180*(-yj + yk)*(-yi + 2*yj - yk) + inter80) + inter48*pow(inter52, 2)*k_angle;
      hessian.at(3*indexes[1]+1,3*indexes[1]+2) += inter18 - inter45*inter46*inter52*inter60*k_angle - inter46*inter47*k_angle*(inter112 + inter139 + inter154 + inter156 + inter174*inter180*inter184*(-yj + yk)*(-3*zj + 3*zk) + inter175*inter179*inter184*(yi - yj)*(3*zi - 3*zj) + inter87 + inter95);
      hessian.at(3*indexes[1]+2,3*indexes[1]+0) += inter35 - inter45*inter46*inter55*inter58*k_angle - inter46*inter47*k_angle*(inter140 + inter141 + inter166 + inter168 + inter174*inter180*inter184*(-3*xj + 3*xk)*(-zj + zk) + inter175*inter179*inter184*(3*xi - 3*xj)*(zi - zj) + inter75 + inter92);
      hessian.at(3*indexes[1]+2,3*indexes[1]+1) += inter18 - inter45*inter46*inter55*inter62*k_angle - inter46*inter47*k_angle*(inter112 + inter139 + inter154 + inter156 + inter174*inter180*inter184*(-3*yj + 3*yk)*(-zj + zk) + inter175*inter179*inter184*(3*yi - 3*yj)*(zi - zj) + inter87 + inter95);
      hessian.at(3*indexes[1]+2,3*indexes[1]+2) += -inter45*inter46*inter55*inter60*k_angle - inter46*inter47*k_angle*(inter163 + inter169 + 2*inter171*inter175*(zi - zj)*(-zi + 2*zj - zk) + 2*inter171*inter176*inter184*(zi - zj)*(-zj + zk) + inter174*inter180*inter184*(-3*zj + 3*zk)*(-zj + zk) + inter175*inter179*inter184*(zi - zj)*(3*zi - 3*zj) + 2*inter176*inter180*(-zj + zk)*(-zi + 2*zj - zk) + inter80) + inter48*pow(inter55, 2)*k_angle;
      hessian.at(3*indexes[1]+0,3*indexes[2]+0) += inter24 - inter45*inter46*inter61*inter64*k_angle - inter46*inter47*k_angle*(inter111 + inter119 + inter120 + inter129 + inter132 + inter174*inter180*inter184*(-xj + xk)*(3*xj - 3*xk) + inter88);
      hessian.at(3*indexes[1]+0,3*indexes[2]+1) += inter20 - inter45*inter46*inter53*inter64*k_angle - inter46*inter47*k_angle*(inter130 + inter162 + inter174*inter180*inter184*(-xj + xk)*(3*yj - 3*yk) + inter70 + inter93);
      hessian.at(3*indexes[1]+0,3*indexes[2]+2) += -inter45*inter46*inter57*inter64*k_angle - inter46*inter47*k_angle*(inter138 + inter155 + inter157 + inter174*inter180*inter184*(-xj + xk)*(3*zj - 3*zk) + inter94) + inter5;
      hessian.at(3*indexes[1]+1,3*indexes[2]+0) += -inter45*inter46*inter52*inter61*k_angle - inter46*inter47*k_angle*(inter122 + inter125 + inter174*inter180*inter184*(3*xj - 3*xk)*(-yj + yk) + inter81 + inter93) + inter8;
      hessian.at(3*indexes[1]+1,3*indexes[2]+1) += inter31 - inter45*inter46*inter52*inter53*k_angle - inter46*inter47*k_angle*(inter113 + inter119 + inter146 + inter174*inter180*inter184*(-yj + yk)*(3*yj - 3*yk) + inter69 + inter88 + inter90);
      hessian.at(3*indexes[1]+1,3*indexes[2]+2) += inter34 - inter45*inter46*inter52*inter57*k_angle - inter46*inter47*k_angle*(inter107 + inter164 + inter167 + inter174*inter180*inter184*(-yj + yk)*(3*zj - 3*zk) + inter78);
      hessian.at(3*indexes[1]+2,3*indexes[2]+0) += inter36 - inter45*inter46*inter55*inter61*k_angle - inter46*inter47*k_angle*(inter105 + inter153 + inter157 + inter174*inter180*inter184*(3*xj - 3*xk)*(-zj + zk) + inter71);
      hessian.at(3*indexes[1]+2,3*indexes[2]+1) += inter17 - inter45*inter46*inter53*inter55*k_angle - inter46*inter47*k_angle*(inter107 + inter128 + inter133 + inter158 + inter174*inter180*inter184*(3*yj - 3*yk)*(-zj + zk));
      hessian.at(3*indexes[1]+2,3*indexes[2]+2) += -inter45*inter46*inter55*inter57*k_angle - inter46*inter47*k_angle*(inter118 + inter119 + inter123 + inter174*inter180*inter184*(-zj + zk)*(3*zj - 3*zk) + inter77 + inter88 + inter98) + inter6;
      hessian.at(3*indexes[2]+0,3*indexes[0]+0) += inter23 + inter28 - inter45*inter46*inter49*inter63*k_angle;
      hessian.at(3*indexes[2]+0,3*indexes[0]+1) += inter30 + inter38 - inter45*inter46*inter56*inter63*k_angle;
      hessian.at(3*indexes[2]+0,3*indexes[0]+2) += inter2 + inter21 - inter45*inter46*inter51*inter63*k_angle;
      hessian.at(3*indexes[2]+1,3*indexes[0]+0) += inter13 + inter43 - inter45*inter46*inter49*inter66*k_angle;
      hessian.at(3*indexes[2]+1,3*indexes[0]+1) += inter11 + inter37 - inter45*inter46*inter56*inter66*k_angle;
      hessian.at(3*indexes[2]+1,3*indexes[0]+2) += inter29 + inter3 - inter45*inter46*inter51*inter66*k_angle;
      hessian.at(3*indexes[2]+2,3*indexes[0]+0) += inter15 + inter32 - inter45*inter46*inter49*inter54*k_angle;
      hessian.at(3*indexes[2]+2,3*indexes[0]+1) += inter0 + inter27 - inter45*inter46*inter54*inter56*k_angle;
      hessian.at(3*indexes[2]+2,3*indexes[0]+2) += inter19 + inter26 - inter45*inter46*inter51*inter54*k_angle;
      hessian.at(3*indexes[2]+0,3*indexes[1]+0) += inter24 - inter45*inter46*inter58*inter63*k_angle - inter46*inter47*k_angle*(inter111 + inter119 + inter120 + inter129 + inter132 + inter174*inter180*inter184*(-3*xj + 3*xk)*(xj - xk) + inter88);
      hessian.at(3*indexes[2]+0,3*indexes[1]+1) += -inter45*inter46*inter62*inter63*k_angle - inter46*inter47*k_angle*(inter122 + inter125 + inter174*inter180*inter184*(xj - xk)*(-3*yj + 3*yk) + inter81 + inter93) + inter8;
      hessian.at(3*indexes[2]+0,3*indexes[1]+2) += inter36 - inter45*inter46*inter60*inter63*k_angle - inter46*inter47*k_angle*(inter105 + inter153 + inter157 + inter174*inter180*inter184*(xj - xk)*(-3*zj + 3*zk) + inter71);
      hessian.at(3*indexes[2]+1,3*indexes[1]+0) += inter20 - inter45*inter46*inter58*inter66*k_angle - inter46*inter47*k_angle*(inter130 + inter162 + inter174*inter180*inter184*(-3*xj + 3*xk)*(yj - yk) + inter70 + inter93);
      hessian.at(3*indexes[2]+1,3*indexes[1]+1) += inter31 - inter45*inter46*inter62*inter66*k_angle - inter46*inter47*k_angle*(inter113 + inter119 + inter146 + inter174*inter180*inter184*(-3*yj + 3*yk)*(yj - yk) + inter69 + inter88 + inter90);
      hessian.at(3*indexes[2]+1,3*indexes[1]+2) += inter17 - inter45*inter46*inter60*inter66*k_angle - inter46*inter47*k_angle*(inter107 + inter128 + inter133 + inter158 + inter174*inter180*inter184*(yj - yk)*(-3*zj + 3*zk));
      hessian.at(3*indexes[2]+2,3*indexes[1]+0) += -inter45*inter46*inter54*inter58*k_angle - inter46*inter47*k_angle*(inter138 + inter155 + inter157 + inter174*inter180*inter184*(-3*xj + 3*xk)*(zj - zk) + inter94) + inter5;
      hessian.at(3*indexes[2]+2,3*indexes[1]+1) += inter34 - inter45*inter46*inter54*inter62*k_angle - inter46*inter47*k_angle*(inter107 + inter164 + inter167 + inter174*inter180*inter184*(-3*yj + 3*yk)*(zj - zk) + inter78);
      hessian.at(3*indexes[2]+2,3*indexes[1]+2) += -inter45*inter46*inter54*inter60*k_angle - inter46*inter47*k_angle*(inter118 + inter119 + inter123 + inter174*inter180*inter184*(-3*zj + 3*zk)*(zj - zk) + inter77 + inter88 + inter98) + inter6;
      hessian.at(3*indexes[2]+0,3*indexes[2]+0) += -inter45*inter46*inter61*inter63*k_angle - inter46*inter47*k_angle*(inter163 + inter174*inter180*inter184*(xj - xk)*(3*xj - 3*xk) + 2*inter176*inter180*(xi - xj)*(xj - xk)) + inter48*pow(inter63, 2)*k_angle;
      hessian.at(3*indexes[2]+0,3*indexes[2]+1) += inter39 - inter45*inter46*inter53*inter63*k_angle - inter46*inter47*k_angle*(inter104 + inter136 + inter174*inter180*inter184*(xj - xk)*(3*yj - 3*yk));
      hessian.at(3*indexes[2]+0,3*indexes[2]+2) += inter16 - inter45*inter46*inter57*inter63*k_angle - inter46*inter47*k_angle*(inter110 + inter174*inter180*inter184*(xj - xk)*(3*zj - 3*zk) + inter74);
      hessian.at(3*indexes[2]+1,3*indexes[2]+0) += inter39 - inter45*inter46*inter61*inter66*k_angle - inter46*inter47*k_angle*(inter104 + inter136 + inter174*inter180*inter184*(3*xj - 3*xk)*(yj - yk));
      hessian.at(3*indexes[2]+1,3*indexes[2]+1) += -inter45*inter46*inter53*inter66*k_angle - inter46*inter47*k_angle*(inter163 + inter174*inter180*inter184*(yj - yk)*(3*yj - 3*yk) + 2*inter176*inter180*(yi - yj)*(yj - yk)) + inter48*pow(inter66, 2)*k_angle;
      hessian.at(3*indexes[2]+1,3*indexes[2]+2) += inter42 - inter45*inter46*inter57*inter66*k_angle - inter46*inter47*k_angle*(inter137 + inter150 + inter174*inter180*inter184*(yj - yk)*(3*zj - 3*zk));
      hessian.at(3*indexes[2]+2,3*indexes[2]+0) += inter16 - inter45*inter46*inter54*inter61*k_angle - inter46*inter47*k_angle*(inter110 + inter174*inter180*inter184*(3*xj - 3*xk)*(zj - zk) + inter74);
      hessian.at(3*indexes[2]+2,3*indexes[2]+1) += inter42 - inter45*inter46*inter53*inter54*k_angle - inter46*inter47*k_angle*(inter137 + inter150 + inter174*inter180*inter184*(3*yj - 3*yk)*(zj - zk));
      hessian.at(3*indexes[2]+2,3*indexes[2]+2) += -inter45*inter46*inter54*inter57*k_angle - inter46*inter47*k_angle*(inter163 + inter174*inter180*inter184*(zj - zk)*(3*zj - 3*zk) + 2*inter176*inter180*(zi - zj)*(zj - zk)) + inter48*pow(inter54, 2)*k_angle;
    }


    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    template <class Matrix>
    void
    T_Molecular_potential_energy_bond_angle_hessian_Urey_Bradley<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Bond_angle_rep& angle, Matrix& hessian)const
    {
      if(hessian.empty())
	hessian.init(3*std::distance(S.particles_begin(), S.particles_end()));
      typename CovalentStructure::Particle_rep p = S.get_particle_rep(angle, 0);
      typename CovalentStructure::Particle_rep q = S.get_particle_rep(angle, 2);
      std::array<int,2> indexes = {S.get_model_position(p),S.get_model_position(q)};

      auto ub_k = PotentialEnergyParameters::Unit_system_traits::value(PotentialEnergyParameters::get_Urey_Bradley_force_constant(S, angle));
      auto ub_eq = PotentialEnergyParameters::Unit_system_traits::value(PotentialEnergyParameters::get_equilibrium_Urey_Bradley(S, angle));

      FT xi = S.get_x(C, p);
      FT yi = S.get_y(C, p);
      FT zi = S.get_z(C, p);
      FT xj = S.get_x(C, q);
      FT yj = S.get_y(C, q);
      FT zj = S.get_z(C, q);

      auto inter42 = pow(-yi + yj, 2);
      auto inter41 = pow(-zi + zj, 2);
      auto inter40 = pow(xi - xj, 2);
      auto inter39 = pow(yi - yj, 2);
      auto inter38 = pow(-xi + xj, 2);
      auto inter37 = pow(zi - zj, 2);
      auto inter36 = inter38 + inter41 + inter42;
      auto inter35 = pow(inter36, -1.0/2.0);
      auto inter34 = 1.0/inter36;
      auto inter33 = pow(inter36, -3.0/2.0);
      auto inter32 = inter34*ub_k*(-xi + xj)*(-zi + zj);
      auto inter31 = inter34*ub_k*(xi - xj)*(zi - zj);
      auto inter30 = inter34*ub_k*(-yi + yj)*(yi - yj);
      auto inter29 = inter34*ub_k*(-zi + zj)*(zi - zj);
      auto inter28 = inter34*ub_k*(-yi + yj)*(-zi + zj);
      auto inter27 = inter34*ub_k*(yi - yj)*(-zi + zj);
      auto inter26 = inter34*ub_k*(-xi + xj)*(zi - zj);
      auto inter25 = inter34*ub_k*(xi - xj)*(-yi + yj);
      auto inter24 = inter34*ub_k*(xi - xj)*(yi - yj);
      auto inter23 = inter34*ub_k*(-xi + xj)*(-yi + yj);
      auto inter22 = inter34*ub_k*(xi - xj)*(-zi + zj);
      auto inter21 = inter34*ub_k*(-xi + xj)*(yi - yj);
      auto inter20 = inter34*ub_k*(-xi + xj)*(xi - xj);
      auto inter19 = sqrt(inter36) - ub_eq;
      auto inter18 = inter34*ub_k*(-yi + yj)*(zi - zj);
      auto inter17 = inter34*ub_k*(yi - yj)*(zi - zj);
      auto inter16 = inter19*inter33*ub_k*(xi - xj)*(yi - yj);
      auto inter15 = -inter19*inter35*ub_k;
      auto inter14 = inter19*inter33*ub_k*(xi - xj)*(-yi + yj);
      auto inter13 = inter19*inter33*ub_k*(yi - yj)*(-zi + zj);
      auto inter12 = inter19*inter33*ub_k*(-xi + xj)*(-zi + zj);
      auto inter11 = inter19*inter33*ub_k*(-xi + xj)*(-yi + yj);
      auto inter10 = inter19*inter33*ub_k*(-xi + xj)*(yi - yj);
      auto inter9 = inter19*inter33*ub_k*(-yi + yj)*(-zi + zj);
      auto inter8 = inter19*inter33*ub_k*(xi - xj)*(zi - zj);
      auto inter7 = inter19*inter33*ub_k*(-yi + yj)*(yi - yj);
      auto inter6 = inter19*inter33*ub_k*(-yi + yj)*(zi - zj);
      auto inter5 = inter19*inter33*ub_k*(yi - yj)*(zi - zj);
      auto inter4 = inter19*inter33*ub_k*(-xi + xj)*(xi - xj);
      auto inter3 = inter19*inter33*ub_k*(-xi + xj)*(zi - zj);
      auto inter2 = inter19*inter33*ub_k*(-zi + zj)*(zi - zj);
      auto inter1 = inter19*inter35*ub_k;
      auto inter0 = inter19*inter33*ub_k*(xi - xj)*(-zi + zj);


      hessian.at(3*indexes[0]+0,3*indexes[0]+0) += inter1 + inter34*inter40*ub_k + inter4;
      hessian.at(3*indexes[0]+0,3*indexes[0]+1) += inter14 + inter24;
      hessian.at(3*indexes[0]+0,3*indexes[0]+2) += inter0 + inter31;
      hessian.at(3*indexes[0]+1,3*indexes[0]+0) += inter10 + inter24;
      hessian.at(3*indexes[0]+1,3*indexes[0]+1) += inter1 + inter34*inter39*ub_k + inter7;
      hessian.at(3*indexes[0]+1,3*indexes[0]+2) += inter13 + inter17;
      hessian.at(3*indexes[0]+2,3*indexes[0]+0) += inter3 + inter31;
      hessian.at(3*indexes[0]+2,3*indexes[0]+1) += inter17 + inter6;
      hessian.at(3*indexes[0]+2,3*indexes[0]+2) += inter1 + inter2 + inter34*inter37*ub_k;
      hessian.at(3*indexes[0]+0,3*indexes[1]+0) += inter15 + inter19*inter33*inter40*ub_k + inter20;
      hessian.at(3*indexes[0]+0,3*indexes[1]+1) += inter16 + inter25;
      hessian.at(3*indexes[0]+0,3*indexes[1]+2) += inter22 + inter8;
      hessian.at(3*indexes[0]+1,3*indexes[1]+0) += inter16 + inter21;
      hessian.at(3*indexes[0]+1,3*indexes[1]+1) += inter15 + inter19*inter33*inter39*ub_k + inter30;
      hessian.at(3*indexes[0]+1,3*indexes[1]+2) += inter27 + inter5;
      hessian.at(3*indexes[0]+2,3*indexes[1]+0) += inter26 + inter8;
      hessian.at(3*indexes[0]+2,3*indexes[1]+1) += inter18 + inter5;
      hessian.at(3*indexes[0]+2,3*indexes[1]+2) += inter15 + inter19*inter33*inter37*ub_k + inter29;
      hessian.at(3*indexes[1]+0,3*indexes[0]+0) += inter15 + inter19*inter33*inter38*ub_k + inter20;
      hessian.at(3*indexes[1]+0,3*indexes[0]+1) += inter11 + inter21;
      hessian.at(3*indexes[1]+0,3*indexes[0]+2) += inter12 + inter26;
      hessian.at(3*indexes[1]+1,3*indexes[0]+0) += inter11 + inter25;
      hessian.at(3*indexes[1]+1,3*indexes[0]+1) += inter15 + inter19*inter33*inter42*ub_k + inter30;
      hessian.at(3*indexes[1]+1,3*indexes[0]+2) += inter18 + inter9;
      hessian.at(3*indexes[1]+2,3*indexes[0]+0) += inter12 + inter22;
      hessian.at(3*indexes[1]+2,3*indexes[0]+1) += inter27 + inter9;
      hessian.at(3*indexes[1]+2,3*indexes[0]+2) += inter15 + inter19*inter33*inter41*ub_k + inter29;
      hessian.at(3*indexes[1]+0,3*indexes[1]+0) += inter1 + inter34*inter38*ub_k + inter4;
      hessian.at(3*indexes[1]+0,3*indexes[1]+1) += inter10 + inter23;
      hessian.at(3*indexes[1]+0,3*indexes[1]+2) += inter3 + inter32;
      hessian.at(3*indexes[1]+1,3*indexes[1]+0) += inter14 + inter23;
      hessian.at(3*indexes[1]+1,3*indexes[1]+1) += inter1 + inter34*inter42*ub_k + inter7;
      hessian.at(3*indexes[1]+1,3*indexes[1]+2) += inter28 + inter6;
      hessian.at(3*indexes[1]+2,3*indexes[1]+0) += inter0 + inter32;
      hessian.at(3*indexes[1]+2,3*indexes[1]+1) += inter13 + inter28;
      hessian.at(3*indexes[1]+2,3*indexes[1]+2) += inter1 + inter2 + inter34*inter41*ub_k;
    }

    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    template <class Matrix>
    void T_Molecular_potential_energy_Lennard_Jones_hessian<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const std::pair<Particle_rep, Particle_rep>& p, Matrix& hessian)const{

      std::array<int,2> indexes = {S.get_model_position(p.first),S.get_model_position(p.second)};

      auto LJ_eps = PotentialEnergyParameters::Unit_system_traits::value(PotentialEnergyParameters::get_Lennard_Jones_epsilon_constant(S, p.first, p.second));
      auto LJ_r = PotentialEnergyParameters::Unit_system_traits::value(PotentialEnergyParameters::get_Lennard_Jones_repulsive_constant(S, p.first, p.second));
      auto LJ_a = PotentialEnergyParameters::Unit_system_traits::value(PotentialEnergyParameters::get_Lennard_Jones_attractive_constant(S, p.first, p.second));

      FT xi = S.get_x(C, p.first);
      FT yi = S.get_y(C, p.first);
      FT zi = S.get_z(C, p.first);
      FT xj = S.get_x(C, p.second);
      FT yj = S.get_y(C, p.second);
      FT zj = S.get_z(C, p.second);

      auto inter24 = pow(-xi + xj, 2) + pow(-yi + yj, 2) + pow(-zi + zj, 2);
      auto inter23 = pow(inter24, -8);
      auto inter22 = pow(inter24, -4);
      auto inter21 = pow(inter24, -5);
      auto inter20 = pow(inter24, -7);
      auto inter19 = LJ_eps*LJ_r*inter23*(-6*yi + 6*yj)*(6*yi - 6*yj);
      auto inter18 = LJ_eps*LJ_r*inter23*(-6*xi + 6*xj)*(-6*yi + 6*yj);
      auto inter17 = LJ_eps*LJ_r*inter23*(-6*yi + 6*yj)*(6*zi - 6*zj);
      auto inter16 = LJ_eps*LJ_r*inter23*(6*xi - 6*xj)*(6*zi - 6*zj);
      auto inter15 = LJ_eps*LJ_r*inter23*(-6*xi + 6*xj)*(6*zi - 6*zj);
      auto inter14 = LJ_eps*LJ_r*inter23*(6*xi - 6*xj)*(-6*zi + 6*zj);
      auto inter13 = LJ_eps*LJ_r*inter23*(-6*xi + 6*xj)*(-6*zi + 6*zj);
      auto inter12 = LJ_eps*LJ_r*inter23*(6*yi - 6*yj)*(-6*zi + 6*zj);
      auto inter11 = -6*LJ_eps*LJ_r*inter20;
      auto inter10 = LJ_eps*LJ_r*inter23*(-6*xi + 6*xj)*(6*yi - 6*yj);
      auto inter9 = LJ_eps*LJ_r*inter23*(-6*zi + 6*zj)*(6*zi - 6*zj);
      auto inter8 = 6*LJ_eps*LJ_r*inter20;
      auto inter7 = LJ_eps*LJ_r*inter23*(6*xi - 6*xj)*(6*yi - 6*yj);
      auto inter6 = LJ_eps*LJ_r*inter23*(6*yi - 6*yj)*(6*zi - 6*zj);
      auto inter5 = LJ_eps*LJ_r*inter23*(6*xi - 6*xj)*(-6*yi + 6*yj);
      auto inter4 = LJ_eps*LJ_r*inter23*(-6*xi + 6*xj)*(6*xi - 6*xj);
      auto inter3 = LJ_eps*LJ_r*inter23*(-6*yi + 6*yj)*(-6*zi + 6*zj);
      auto inter2 = LJ_a + LJ_r/pow(inter24, 3);
      auto inter1 = -6*LJ_eps*inter2*inter22;
      auto inter0 = 6*LJ_eps*inter2*inter22;


      hessian.at(3*indexes[0]+0,3*indexes[0]+0) += LJ_eps*LJ_r*inter23*(-14*xi + 14*xj)*(-6*xi + 6*xj) + LJ_eps*LJ_r*inter23*pow(-6*xi + 6*xj, 2) + LJ_eps*inter2*inter21*(-8*xi + 8*xj)*(-6*xi + 6*xj) + inter1 + inter11;
      hessian.at(3*indexes[0]+0,3*indexes[0]+1) += LJ_eps*LJ_r*inter23*(-6*xi + 6*xj)*(-14*yi + 14*yj) + LJ_eps*inter2*inter21*(-6*xi + 6*xj)*(-8*yi + 8*yj) + inter18;
      hessian.at(3*indexes[0]+0,3*indexes[0]+2) += LJ_eps*LJ_r*inter23*(-6*xi + 6*xj)*(-14*zi + 14*zj) + LJ_eps*inter2*inter21*(-6*xi + 6*xj)*(-8*zi + 8*zj) + inter13;
      hessian.at(3*indexes[0]+1,3*indexes[0]+0) += LJ_eps*LJ_r*inter23*(-14*xi + 14*xj)*(-6*yi + 6*yj) + LJ_eps*inter2*inter21*(-8*xi + 8*xj)*(-6*yi + 6*yj) + inter18;
      hessian.at(3*indexes[0]+1,3*indexes[0]+1) += LJ_eps*LJ_r*inter23*(-14*yi + 14*yj)*(-6*yi + 6*yj) + LJ_eps*LJ_r*inter23*pow(-6*yi + 6*yj, 2) + LJ_eps*inter2*inter21*(-8*yi + 8*yj)*(-6*yi + 6*yj) + inter1 + inter11;
      hessian.at(3*indexes[0]+1,3*indexes[0]+2) += LJ_eps*LJ_r*inter23*(-6*yi + 6*yj)*(-14*zi + 14*zj) + LJ_eps*inter2*inter21*(-6*yi + 6*yj)*(-8*zi + 8*zj) + inter3;
      hessian.at(3*indexes[0]+2,3*indexes[0]+0) += LJ_eps*LJ_r*inter23*(-14*xi + 14*xj)*(-6*zi + 6*zj) + LJ_eps*inter2*inter21*(-8*xi + 8*xj)*(-6*zi + 6*zj) + inter13;
      hessian.at(3*indexes[0]+2,3*indexes[0]+1) += LJ_eps*LJ_r*inter23*(-14*yi + 14*yj)*(-6*zi + 6*zj) + LJ_eps*inter2*inter21*(-8*yi + 8*yj)*(-6*zi + 6*zj) + inter3;
      hessian.at(3*indexes[0]+2,3*indexes[0]+2) += LJ_eps*LJ_r*inter23*(-14*zi + 14*zj)*(-6*zi + 6*zj) + LJ_eps*LJ_r*inter23*pow(-6*zi + 6*zj, 2) + LJ_eps*inter2*inter21*(-8*zi + 8*zj)*(-6*zi + 6*zj) + inter1 + inter11;
      hessian.at(3*indexes[0]+0,3*indexes[1]+0) += LJ_eps*LJ_r*inter23*(-6*xi + 6*xj)*(14*xi - 14*xj) + LJ_eps*inter2*inter21*(-6*xi + 6*xj)*(8*xi - 8*xj) + inter0 + inter4 + inter8;
      hessian.at(3*indexes[0]+0,3*indexes[1]+1) += LJ_eps*LJ_r*inter23*(-6*xi + 6*xj)*(14*yi - 14*yj) + LJ_eps*inter2*inter21*(-6*xi + 6*xj)*(8*yi - 8*yj) + inter10;
      hessian.at(3*indexes[0]+0,3*indexes[1]+2) += LJ_eps*LJ_r*inter23*(-6*xi + 6*xj)*(14*zi - 14*zj) + LJ_eps*inter2*inter21*(-6*xi + 6*xj)*(8*zi - 8*zj) + inter15;
      hessian.at(3*indexes[0]+1,3*indexes[1]+0) += LJ_eps*LJ_r*inter23*(14*xi - 14*xj)*(-6*yi + 6*yj) + LJ_eps*inter2*inter21*(8*xi - 8*xj)*(-6*yi + 6*yj) + inter5;
      hessian.at(3*indexes[0]+1,3*indexes[1]+1) += LJ_eps*LJ_r*inter23*(-6*yi + 6*yj)*(14*yi - 14*yj) + LJ_eps*inter2*inter21*(-6*yi + 6*yj)*(8*yi - 8*yj) + inter0 + inter19 + inter8;
      hessian.at(3*indexes[0]+1,3*indexes[1]+2) += LJ_eps*LJ_r*inter23*(-6*yi + 6*yj)*(14*zi - 14*zj) + LJ_eps*inter2*inter21*(-6*yi + 6*yj)*(8*zi - 8*zj) + inter17;
      hessian.at(3*indexes[0]+2,3*indexes[1]+0) += LJ_eps*LJ_r*inter23*(14*xi - 14*xj)*(-6*zi + 6*zj) + LJ_eps*inter2*inter21*(8*xi - 8*xj)*(-6*zi + 6*zj) + inter14;
      hessian.at(3*indexes[0]+2,3*indexes[1]+1) += LJ_eps*LJ_r*inter23*(14*yi - 14*yj)*(-6*zi + 6*zj) + LJ_eps*inter2*inter21*(8*yi - 8*yj)*(-6*zi + 6*zj) + inter12;
      hessian.at(3*indexes[0]+2,3*indexes[1]+2) += LJ_eps*LJ_r*inter23*(-6*zi + 6*zj)*(14*zi - 14*zj) + LJ_eps*inter2*inter21*(-6*zi + 6*zj)*(8*zi - 8*zj) + inter0 + inter8 + inter9;
      hessian.at(3*indexes[1]+0,3*indexes[0]+0) += LJ_eps*LJ_r*inter23*(-14*xi + 14*xj)*(6*xi - 6*xj) + LJ_eps*inter2*inter21*(-8*xi + 8*xj)*(6*xi - 6*xj) + inter0 + inter4 + inter8;
      hessian.at(3*indexes[1]+0,3*indexes[0]+1) += LJ_eps*LJ_r*inter23*(6*xi - 6*xj)*(-14*yi + 14*yj) + LJ_eps*inter2*inter21*(6*xi - 6*xj)*(-8*yi + 8*yj) + inter5;
      hessian.at(3*indexes[1]+0,3*indexes[0]+2) += LJ_eps*LJ_r*inter23*(6*xi - 6*xj)*(-14*zi + 14*zj) + LJ_eps*inter2*inter21*(6*xi - 6*xj)*(-8*zi + 8*zj) + inter14;
      hessian.at(3*indexes[1]+1,3*indexes[0]+0) += LJ_eps*LJ_r*inter23*(-14*xi + 14*xj)*(6*yi - 6*yj) + LJ_eps*inter2*inter21*(-8*xi + 8*xj)*(6*yi - 6*yj) + inter10;
      hessian.at(3*indexes[1]+1,3*indexes[0]+1) += LJ_eps*LJ_r*inter23*(-14*yi + 14*yj)*(6*yi - 6*yj) + LJ_eps*inter2*inter21*(-8*yi + 8*yj)*(6*yi - 6*yj) + inter0 + inter19 + inter8;
      hessian.at(3*indexes[1]+1,3*indexes[0]+2) += LJ_eps*LJ_r*inter23*(6*yi - 6*yj)*(-14*zi + 14*zj) + LJ_eps*inter2*inter21*(6*yi - 6*yj)*(-8*zi + 8*zj) + inter12;
      hessian.at(3*indexes[1]+2,3*indexes[0]+0) += LJ_eps*LJ_r*inter23*(-14*xi + 14*xj)*(6*zi - 6*zj) + LJ_eps*inter2*inter21*(-8*xi + 8*xj)*(6*zi - 6*zj) + inter15;
      hessian.at(3*indexes[1]+2,3*indexes[0]+1) += LJ_eps*LJ_r*inter23*(-14*yi + 14*yj)*(6*zi - 6*zj) + LJ_eps*inter2*inter21*(-8*yi + 8*yj)*(6*zi - 6*zj) + inter17;
      hessian.at(3*indexes[1]+2,3*indexes[0]+2) += LJ_eps*LJ_r*inter23*(-14*zi + 14*zj)*(6*zi - 6*zj) + LJ_eps*inter2*inter21*(-8*zi + 8*zj)*(6*zi - 6*zj) + inter0 + inter8 + inter9;
      hessian.at(3*indexes[1]+0,3*indexes[1]+0) += LJ_eps*LJ_r*inter23*pow(6*xi - 6*xj, 2) + LJ_eps*LJ_r*inter23*(6*xi - 6*xj)*(14*xi - 14*xj) + LJ_eps*inter2*inter21*(6*xi - 6*xj)*(8*xi - 8*xj) + inter1 + inter11;
      hessian.at(3*indexes[1]+0,3*indexes[1]+1) += LJ_eps*LJ_r*inter23*(6*xi - 6*xj)*(14*yi - 14*yj) + LJ_eps*inter2*inter21*(6*xi - 6*xj)*(8*yi - 8*yj) + inter7;
      hessian.at(3*indexes[1]+0,3*indexes[1]+2) += LJ_eps*LJ_r*inter23*(6*xi - 6*xj)*(14*zi - 14*zj) + LJ_eps*inter2*inter21*(6*xi - 6*xj)*(8*zi - 8*zj) + inter16;
      hessian.at(3*indexes[1]+1,3*indexes[1]+0) += LJ_eps*LJ_r*inter23*(14*xi - 14*xj)*(6*yi - 6*yj) + LJ_eps*inter2*inter21*(8*xi - 8*xj)*(6*yi - 6*yj) + inter7;
      hessian.at(3*indexes[1]+1,3*indexes[1]+1) += LJ_eps*LJ_r*inter23*pow(6*yi - 6*yj, 2) + LJ_eps*LJ_r*inter23*(6*yi - 6*yj)*(14*yi - 14*yj) + LJ_eps*inter2*inter21*(6*yi - 6*yj)*(8*yi - 8*yj) + inter1 + inter11;
      hessian.at(3*indexes[1]+1,3*indexes[1]+2) += LJ_eps*LJ_r*inter23*(6*yi - 6*yj)*(14*zi - 14*zj) + LJ_eps*inter2*inter21*(6*yi - 6*yj)*(8*zi - 8*zj) + inter6;
      hessian.at(3*indexes[1]+2,3*indexes[1]+0) += LJ_eps*LJ_r*inter23*(14*xi - 14*xj)*(6*zi - 6*zj) + LJ_eps*inter2*inter21*(8*xi - 8*xj)*(6*zi - 6*zj) + inter16;
      hessian.at(3*indexes[1]+2,3*indexes[1]+1) += LJ_eps*LJ_r*inter23*(14*yi - 14*yj)*(6*zi - 6*zj) + LJ_eps*inter2*inter21*(8*yi - 8*yj)*(6*zi - 6*zj) + inter6;
      hessian.at(3*indexes[1]+2,3*indexes[1]+2) += LJ_eps*LJ_r*inter23*pow(6*zi - 6*zj, 2) + LJ_eps*LJ_r*inter23*(6*zi - 6*zj)*(14*zi - 14*zj) + LJ_eps*inter2*inter21*(6*zi - 6*zj)*(8*zi - 8*zj) + inter1 + inter11;
    }

    template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
    template <class Matrix>
    void T_Molecular_potential_energy_electrostatic_hessian<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const std::pair<Particle_rep, Particle_rep>& p, Matrix& hessian)const{

      std::array<int,2> indexes = {S.get_model_position(p.first),S.get_model_position(p.second)};

      auto eps0  = PotentialEnergyParameters::Unit_system_traits::value(PotentialEnergyParameters::get_dielectric_constant(S, p.first, p.second));
      if(eps0 == 0) return;

      FT xi = S.get_x(C, p.first);
      FT yi = S.get_y(C, p.first);
      FT zi = S.get_z(C, p.first);
      FT xj = S.get_x(C, p.second);
      FT yj = S.get_y(C, p.second);
      FT zj = S.get_z(C, p.second);

      auto qi  = PotentialEnergyParameters::Unit_system_traits::value(PotentialEnergyParameters::get_electrostatic_charge(S, p.first));
      auto qj  = PotentialEnergyParameters::Unit_system_traits::value(PotentialEnergyParameters::get_electrostatic_charge(S, p.second));

      auto inter4 = pow(-xi + xj, 2) + pow(-yi + yj, 2) + pow(-zi + zj, 2);
      auto inter3 = pow(inter4, -5.0L/2.0L);
      auto inter2 = pow(inter4, -3.0L/2.0L);
      auto inter1 = inter2*qi*qj/eps0;
      auto inter0 = -inter2*qi*qj/eps0;


      hessian.at(3*indexes[0]+0,3*indexes[0]+0) += inter0 + inter3*qi*qj*(-3*xi + 3*xj)*(-xi + xj)/eps0;
      hessian.at(3*indexes[0]+0,3*indexes[0]+1) += inter3*qi*qj*(-xi + xj)*(-3*yi + 3*yj)/eps0;
      hessian.at(3*indexes[0]+0,3*indexes[0]+2) += inter3*qi*qj*(-xi + xj)*(-3*zi + 3*zj)/eps0;
      hessian.at(3*indexes[0]+1,3*indexes[0]+0) += inter3*qi*qj*(-3*xi + 3*xj)*(-yi + yj)/eps0;
      hessian.at(3*indexes[0]+1,3*indexes[0]+1) += inter0 + inter3*qi*qj*(-3*yi + 3*yj)*(-yi + yj)/eps0;
      hessian.at(3*indexes[0]+1,3*indexes[0]+2) += inter3*qi*qj*(-yi + yj)*(-3*zi + 3*zj)/eps0;
      hessian.at(3*indexes[0]+2,3*indexes[0]+0) += inter3*qi*qj*(-3*xi + 3*xj)*(-zi + zj)/eps0;
      hessian.at(3*indexes[0]+2,3*indexes[0]+1) += inter3*qi*qj*(-3*yi + 3*yj)*(-zi + zj)/eps0;
      hessian.at(3*indexes[0]+2,3*indexes[0]+2) += inter0 + inter3*qi*qj*(-3*zi + 3*zj)*(-zi + zj)/eps0;
      hessian.at(3*indexes[0]+0,3*indexes[1]+0) += inter1 + inter3*qi*qj*(-xi + xj)*(3*xi - 3*xj)/eps0;
      hessian.at(3*indexes[0]+0,3*indexes[1]+1) += inter3*qi*qj*(-xi + xj)*(3*yi - 3*yj)/eps0;
      hessian.at(3*indexes[0]+0,3*indexes[1]+2) += inter3*qi*qj*(-xi + xj)*(3*zi - 3*zj)/eps0;
      hessian.at(3*indexes[0]+1,3*indexes[1]+0) += inter3*qi*qj*(3*xi - 3*xj)*(-yi + yj)/eps0;
      hessian.at(3*indexes[0]+1,3*indexes[1]+1) += inter1 + inter3*qi*qj*(-yi + yj)*(3*yi - 3*yj)/eps0;
      hessian.at(3*indexes[0]+1,3*indexes[1]+2) += inter3*qi*qj*(-yi + yj)*(3*zi - 3*zj)/eps0;
      hessian.at(3*indexes[0]+2,3*indexes[1]+0) += inter3*qi*qj*(3*xi - 3*xj)*(-zi + zj)/eps0;
      hessian.at(3*indexes[0]+2,3*indexes[1]+1) += inter3*qi*qj*(3*yi - 3*yj)*(-zi + zj)/eps0;
      hessian.at(3*indexes[0]+2,3*indexes[1]+2) += inter1 + inter3*qi*qj*(-zi + zj)*(3*zi - 3*zj)/eps0;
      hessian.at(3*indexes[1]+0,3*indexes[0]+0) += inter1 + inter3*qi*qj*(-3*xi + 3*xj)*(xi - xj)/eps0;
      hessian.at(3*indexes[1]+0,3*indexes[0]+1) += inter3*qi*qj*(xi - xj)*(-3*yi + 3*yj)/eps0;
      hessian.at(3*indexes[1]+0,3*indexes[0]+2) += inter3*qi*qj*(xi - xj)*(-3*zi + 3*zj)/eps0;
      hessian.at(3*indexes[1]+1,3*indexes[0]+0) += inter3*qi*qj*(-3*xi + 3*xj)*(yi - yj)/eps0;
      hessian.at(3*indexes[1]+1,3*indexes[0]+1) += inter1 + inter3*qi*qj*(-3*yi + 3*yj)*(yi - yj)/eps0;
      hessian.at(3*indexes[1]+1,3*indexes[0]+2) += inter3*qi*qj*(yi - yj)*(-3*zi + 3*zj)/eps0;
      hessian.at(3*indexes[1]+2,3*indexes[0]+0) += inter3*qi*qj*(-3*xi + 3*xj)*(zi - zj)/eps0;
      hessian.at(3*indexes[1]+2,3*indexes[0]+1) += inter3*qi*qj*(-3*yi + 3*yj)*(zi - zj)/eps0;
      hessian.at(3*indexes[1]+2,3*indexes[0]+2) += inter1 + inter3*qi*qj*(-3*zi + 3*zj)*(zi - zj)/eps0;
      hessian.at(3*indexes[1]+0,3*indexes[1]+0) += inter0 + inter3*qi*qj*(xi - xj)*(3*xi - 3*xj)/eps0;
      hessian.at(3*indexes[1]+0,3*indexes[1]+1) += inter3*qi*qj*(xi - xj)*(3*yi - 3*yj)/eps0;
      hessian.at(3*indexes[1]+0,3*indexes[1]+2) += inter3*qi*qj*(xi - xj)*(3*zi - 3*zj)/eps0;
      hessian.at(3*indexes[1]+1,3*indexes[1]+0) += inter3*qi*qj*(3*xi - 3*xj)*(yi - yj)/eps0;
      hessian.at(3*indexes[1]+1,3*indexes[1]+1) += inter0 + inter3*qi*qj*(yi - yj)*(3*yi - 3*yj)/eps0;
      hessian.at(3*indexes[1]+1,3*indexes[1]+2) += inter3*qi*qj*(yi - yj)*(3*zi - 3*zj)/eps0;
      hessian.at(3*indexes[1]+2,3*indexes[1]+0) += inter3*qi*qj*(3*xi - 3*xj)*(zi - zj)/eps0;
      hessian.at(3*indexes[1]+2,3*indexes[1]+1) += inter3*qi*qj*(3*yi - 3*yj)*(zi - zj)/eps0;
      hessian.at(3*indexes[1]+2,3*indexes[1]+2) += inter0 + inter3*qi*qj*(zi - zj)*(3*zi - 3*zj)/eps0;
    }

#ifndef BOOST_NO_CXX11_VARIADIC_TEMPLATES
    template <class Visitor, class Term, typename... Terms>
    template <class Matrix>
    void
    T_Molecular_potential_energy_hessian_contribution<Visitor, Term, Terms...>::operator()(const Conformation& C, const Covalent_structure& S, Matrix& hessian)const
    {
      T_Molecular_potential_energy_hessian_contribution<Visitor, Term>()(C, S, hessian);
      T_Molecular_potential_energy_hessian_contribution<Visitor, Terms...>()(C, S, hessian);
    }
    template <class Visitor, class Term>
    template <class Matrix>
    void
    T_Molecular_potential_energy_hessian_contribution<Visitor, Term>::operator()(const Conformation& C, const Covalent_structure& S, Matrix& hessian)const
    {
      Term term;
      if(hessian.empty())
	hessian.init(3*std::distance(S.particles_begin(), S.particles_end()));
      for(typename Visitor::Iterator it = Visitor::begin(S); it != Visitor::end(S); it++)
        term(C, S, *it, hessian);
    }
#else
    template <class Visitor, class Term>
    template <class Matrix>
    void
    T_Molecular_potential_energy_hessian_contribution<Visitor, Term>::operator()(const Conformation& C, const Covalent_structure& S, Matrix& hessian)const
    {
      if(hessian.empty())
	hessian.init(3*std::distance(S.particles_begin(), S.particles_end()));

      Term term;
      for(typename Visitor::Iterator it = Visitor::begin(S); it != Visitor::end(S); it++)
        term(C, S, *it, hessian);
    }
#endif


#ifndef BOOST_NO_CXX11_VARIADIC_TEMPLATES
    template <class Contribution, typename... Contributions>
    template <class Matrix>
    void
    T_Molecular_potential_energy_hessian<Contribution, Contributions...>::operator()(const Conformation& C, const Covalent_structure& S, Matrix& hessian)const
    {
      T_Molecular_potential_energy_hessian<Contribution>()(C, S, hessian);
      T_Molecular_potential_energy_hessian<Contributions...>()(C, S, hessian);
    }
    template <class Contribution>
    template <class Matrix> 
    void
    T_Molecular_potential_energy_hessian<Contribution>::operator()(const Conformation& C, const Covalent_structure& S, Matrix& hessian)const
    {
      Contribution c;
      if(hessian.empty())
	hessian.init(3*std::distance(S.particles_begin(), S.particles_end()));
      c(C, S, hessian);
    }
#endif

    template <class MolecularPotentialEnergy, class PotentialEnergyParameters>
    template <class Matrix>
    void
    T_Molecular_potential_energy_numerical_hessian<MolecularPotentialEnergy, PotentialEnergyParameters>::operator()
      (const Conformation& C, const Covalent_structure& S, Matrix& hessian, const FT& epsilon)const
    {
      MolecularPotentialEnergy energy;
      std::size_t dim = SBL::Models::T_Conformation_traits<Conformation>::dimension(C);
      hessian.init(dim);

      Conformation Cx = C;
      for(std::size_t i = 0; i < dim; i++)
	{
	  for(std::size_t j = 0; j < dim; j++){
            if( i == j){
	      SBL::Models::T_Conformation_traits<Conformation>::at(Cx, i) = SBL::Models::T_Conformation_traits<Conformation>::at(C, i) - epsilon;
	      auto a = PotentialEnergyParameters::Unit_system_traits::value(energy(Cx,S));

	      SBL::Models::T_Conformation_traits<Conformation>::at(Cx, i) = SBL::Models::T_Conformation_traits<Conformation>::at(C, i);
	      auto b = PotentialEnergyParameters::Unit_system_traits::value(energy(Cx,S));

	      SBL::Models::T_Conformation_traits<Conformation>::at(Cx, i) = SBL::Models::T_Conformation_traits<Conformation>::at(C, i) + epsilon;
	      auto c = PotentialEnergyParameters::Unit_system_traits::value(energy(Cx,S));

	      SBL::Models::T_Conformation_traits<Conformation>::at(Cx, i) = SBL::Models::T_Conformation_traits<Conformation>::at(C, i);

		
	      hessian.at(i,j) = 1./(epsilon*epsilon) * (a - 2.*b + c);
            }
            else{
	      SBL::Models::T_Conformation_traits<Conformation>::at(Cx, i) = SBL::Models::T_Conformation_traits<Conformation>::at(C, i) - epsilon;
	      SBL::Models::T_Conformation_traits<Conformation>::at(Cx, j) = SBL::Models::T_Conformation_traits<Conformation>::at(C, j) - epsilon;
	      auto a = PotentialEnergyParameters::Unit_system_traits::value(energy(Cx,S));

	      SBL::Models::T_Conformation_traits<Conformation>::at(Cx, i) = SBL::Models::T_Conformation_traits<Conformation>::at(C, i) + epsilon;
	      SBL::Models::T_Conformation_traits<Conformation>::at(Cx, j) = SBL::Models::T_Conformation_traits<Conformation>::at(C, j) + epsilon;
	      auto b = PotentialEnergyParameters::Unit_system_traits::value(energy(Cx,S));

	      SBL::Models::T_Conformation_traits<Conformation>::at(Cx, i) = SBL::Models::T_Conformation_traits<Conformation>::at(C, i) + epsilon;
	      SBL::Models::T_Conformation_traits<Conformation>::at(Cx, j) = SBL::Models::T_Conformation_traits<Conformation>::at(C, j) - epsilon;
	      auto c = PotentialEnergyParameters::Unit_system_traits::value(energy(Cx,S));

	      SBL::Models::T_Conformation_traits<Conformation>::at(Cx, i) = SBL::Models::T_Conformation_traits<Conformation>::at(C, i) - epsilon;
	      SBL::Models::T_Conformation_traits<Conformation>::at(Cx, j) = SBL::Models::T_Conformation_traits<Conformation>::at(C, j) + epsilon;
	      auto d = PotentialEnergyParameters::Unit_system_traits::value(energy(Cx,S));

	      SBL::Models::T_Conformation_traits<Conformation>::at(Cx, i) = SBL::Models::T_Conformation_traits<Conformation>::at(C, i);
	      SBL::Models::T_Conformation_traits<Conformation>::at(Cx, j) = SBL::Models::T_Conformation_traits<Conformation>::at(C, j);

	      hessian.at(i,j) = 1./(4*epsilon*epsilon) * (a + b -c - d);
            }
	  }
	}
    }
  }//end namespace CSB

}//end namespace SBL

#endif
