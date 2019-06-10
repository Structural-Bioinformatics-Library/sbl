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
//                 Augustin Lechevallier
//                 Tom Dreyfus
// Contact       : sbl-contact@inria.fr
//                
//
#ifndef _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_HESSIAN_HPP_
#define _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_HESSIAN_HPP_


/**
   \file Molecular_potential_energy_hessian.hpp
   \brief hessian functors based on molecular potential energy functions defined in Molecular_potential_energy.hpp
   \author Frederic Cazals and Augustin Lechevallier and Tom Dreyfus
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


#include <eigen3/Eigen/Dense>

namespace SBL
{
namespace CSB
{


template<class T>
class Matrix{
public:

    Matrix() = default;

    Matrix(int n,int m):data(n*m,0),num_row(n),num_col(m){}

    T& at(int i,int j){
        return data[i + j*num_row];
    }

    void resize(int rows,int cols,T val){
        num_row = rows;
        num_col = cols;
        data.resize(rows*cols,val);
        data.reserve(rows*cols);
    }

    bool empty(){return data.empty();}

    int get_num_row(){return num_row;}
    int get_num_col(){return num_col;}

    int num_row = 0;
    int num_col = 0;

    std::vector<T> data;
};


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
class T_Molecular_potential_energy_torsion_angle_hessian_periodic;
template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
class T_Molecular_potential_energy_torsion_angle_hessian_Fourier;
template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
class T_Molecular_potential_energy_torsion_angle_hessian_Ryckaert_Bellemans;
template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
class T_Molecular_potential_energy_torsion_angle_hessian_in_linear_structure;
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

    inline void operator()(const ConformationType& C, const CovalentStructure& S, const Bond_rep& bond, Matrix<FT>& hessian)const;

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

    inline void operator()(const ConformationType& C, const CovalentStructure& S, const Bond_angle_rep& angle, Matrix<FT>& hessian)const;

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

    inline void operator()(const ConformationType& C, const CovalentStructure& S, const Bond_angle_rep& angle, std::vector<Molar_energy_hessian_quantity>& hessian)const;

};//end class T_Molecular_potential_energy_bond_angle_hessian_Urey_Bradley

/**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_torsion_angle_hessian_harmonic,
       
       Defines the harmonic hessian associated to the proper dihedral angle contribution.,

       \details Defines the harmonic hessian associated to the proper dihedral angle contribution.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as the class SBL::IO::T_Potential_energy_parameters

       }
    */
template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
class T_Molecular_potential_energy_torsion_angle_hessian_harmonic
{

public:

    typedef T_Molecular_potential_energy_torsion_angle_hessian_harmonic<ConformationType, CovalentStructure,
    PotentialEnergyParameters> Self;

    typedef ConformationType                   Conformation;

    typedef PotentialEnergyParameters          Potential_energy_parameters;
    typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;

    typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;

    typedef typename Conformation_traits::FT FT;

    typedef typename CovalentStructure::Torsion_angle_rep Torsion_angle_rep;

    typedef typename PotentialEnergyParameters::Unit_system_traits Unit_system_traits;

    typedef typename Unit_system_traits::Molar_energy_hessian_quantity Molar_energy_hessian_quantity;

public:

    inline void operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle, std::vector<Molar_energy_hessian_quantity>& hessian)const;

};//end class T_Molecular_potential_energy_torsion_angle_hessian_harmonic

/**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_torsion_angle_hessian_periodic,
       
       Defines the periodic hessian associated to the proper dihedral angle contribution.,

       \details Note that if this hessian is used\, 1-4 LJ special interactions have to be included (i.e interactions between first and fourth particles of a proper dihedral angle).

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as the class SBL::IO::T_Potential_energy_parameters

       }
    */
template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
class T_Molecular_potential_energy_torsion_angle_hessian_periodic
{

public:

    typedef T_Molecular_potential_energy_torsion_angle_hessian_periodic<ConformationType, CovalentStructure,
    PotentialEnergyParameters> Self;

    typedef ConformationType                   Conformation;

    typedef PotentialEnergyParameters          Potential_energy_parameters;
    typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;

    typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;

    typedef typename Conformation_traits::FT FT;

    typedef typename CovalentStructure::Torsion_angle_rep Torsion_angle_rep;

    typedef typename PotentialEnergyParameters::Unit_system_traits Unit_system_traits;

    typedef typename Unit_system_traits::Molar_energy_hessian_quantity Molar_energy_hessian_quantity;

    typedef typename Unit_system_traits::Molar_energy_quantity Molar_energy_quantity;

public:

    inline void operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle, Matrix<FT>& hessian)const;

};//end class T_Molecular_potential_energy_torsion_angle_hessian_periodic

/**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_torsion_angle_hessian_Fourier,
       
       Defines the Fourier hessian associated to the proper dihedral angle contribution.,

       \details Defines the Fourier hessian associated to the proper dihedral angle contribution.

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as the class SBL::IO::T_Potential_energy_parameters

       }
    */
template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
class T_Molecular_potential_energy_torsion_angle_hessian_Fourier
{

public:

    typedef T_Molecular_potential_energy_torsion_angle_hessian_Fourier<ConformationType, CovalentStructure,
    PotentialEnergyParameters> Self;

    typedef ConformationType                   Conformation;

    typedef PotentialEnergyParameters          Potential_energy_parameters;
    typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;

    typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;

    typedef typename Conformation_traits::FT FT;

    typedef typename CovalentStructure::Torsion_angle_rep Torsion_angle_rep;

    typedef typename PotentialEnergyParameters::Unit_system_traits Unit_system_traits;

    typedef typename Unit_system_traits::Molar_energy_hessian_quantity Molar_energy_hessian_quantity;

public:

    inline void operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle, std::vector<Molar_energy_hessian_quantity>& hessian)const;

};//end class T_Molecular_potential_energy_torsion_angle_hessian_Fourier

/**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_torsion_angle_hessian_Ryckaert_Bellemans,
       
       Defines the Ryckaert_Bellemans hessian associated to the proper dihedral angle contribution. ,

       \details Values for the five coefficients are taken from Gromacs. Note that if this hessian is used\, 1-4 LJ special interactions are excluded (i.e interactions between first and fourth particles of a proper dihedral angle).

       \tparam ConformationType The type of the input geometric conformation\, as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure The type of the input covalent structure\, as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as the class SBL::IO::T_Potential_energy_parameters

       }
    */
template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
class T_Molecular_potential_energy_torsion_angle_hessian_Ryckaert_Bellemans
{

public:

    typedef T_Molecular_potential_energy_torsion_angle_hessian_Ryckaert_Bellemans<ConformationType, CovalentStructure,
    PotentialEnergyParameters> Self;

    typedef ConformationType                   Conformation;

    typedef PotentialEnergyParameters          Potential_energy_parameters;
    typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;

    typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;

    typedef typename Conformation_traits::FT FT;

    typedef typename CovalentStructure::Torsion_angle_rep Torsion_angle_rep;

    typedef typename PotentialEnergyParameters::Unit_system_traits Unit_system_traits;

    typedef typename Unit_system_traits::Molar_energy_hessian_quantity Molar_energy_hessian_quantity;

public:

    inline void operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle, std::vector<Molar_energy_hessian_quantity>& hessian)const;

};//end class T_Molecular_potential_energy_torsion_angle_hessian_Ryckaert_Bellemans


/**
       \sbl_add_package_main_class{Molecular_potential_energy,T_Molecular_potential_energy_torsion_angle_hessian_in_linear_structure,
       
       Defines the hessian associated to the torsion angle contribution in a linear structure.,

       \details It uses knowledge on the secondary structure to infer this term.

       \tparam ConformationType Type of the input geometric conformation as defined in the package \sbl_ref_package{ConformationTraits}

       \tparam CovalentStructure Type of the input covalent structure as defined in the package \sbl_ref_package{Molecular_covalent_structure}

       \tparam PotentialEnergyParameters Class defining the parameters of the associated force field as the class SBL::IO::T_Potential_energy_parameters

       }
    */
template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
class T_Molecular_potential_energy_torsion_angle_hessian_in_linear_structure
{

public:

    typedef T_Molecular_potential_energy_torsion_angle_hessian_in_linear_structure<ConformationType, CovalentStructure,
    PotentialEnergyParameters> Self;

    typedef ConformationType                   Conformation;

    typedef T_Molecular_primitive_internal_coordinates<Conformation, CovalentStructure> Internal_coordinates;

    typedef SBL::Models::T_Conformation_traits<Conformation>                            Conformation_traits;

    typedef typename Conformation_traits::FT FT;

    typedef typename CovalentStructure::Torsion_angle_rep Torsion_angle_rep;

    typedef PotentialEnergyParameters Potential_energy_parameters;

    typedef typename PotentialEnergyParameters::Unit_system_traits Unit_system_traits;

    typedef typename Unit_system_traits::Molar_energy_quantity Molar_energy_quantity;

    typedef typename Unit_system_traits::Molar_energy_hessian_quantity Molar_energy_hessian_quantity;

public:

    inline void operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle, Matrix<FT>& hessian)const;

};//end class T_Molecular_potential_energy_torsion_angle_hessian_in_linear_structure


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

    inline void operator()(const ConformationType& C, const CovalentStructure& S, const std::pair<Particle_rep, Particle_rep>& p, Matrix<FT>& hessian)const;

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

    inline void operator()(const ConformationType& C, const CovalentStructure& S, const std::pair<Particle_rep, Particle_rep>& p, Matrix<FT>& hessian)const;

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

    inline void operator()(const Conformation& C, const Covalent_structure& S, Matrix<FT>& hessian)const;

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

    inline void operator()(const Conformation& C, const Covalent_structure& S, Matrix<FT>& hessian)const;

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

    inline void operator()(const Conformation& C, const Covalent_structure& S, std::vector<Molar_energy_hessian_quantity>& hessian)const;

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

    inline void operator()(const Conformation& C, const Covalent_structure& S, std::vector<Molar_energy_hessian_quantity>& hessian)const;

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

    inline void operator()(const Conformation& C, const Covalent_structure& S, std::vector<Molar_energy_hessian_quantity>& hessian)const;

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

    inline void operator()(const Conformation& C, const Covalent_structure& S, Matrix<FT>& hessian, const FT& epsilon = 0.1)const;

};//end class T_Molecular_potential_energy_numerical_hessian




template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
void
T_Molecular_potential_energy_bond_length_hessian_harmonic<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Bond_rep& bond, Matrix<FT>& hessian)const
{

    std::pair<typename CovalentStructure::Particle_rep, typename CovalentStructure::Particle_rep> p = S.get_particles(bond);
    std::array<int,2> indexes = {S.get_model_position(p.first),S.get_model_position(p.second)};

    auto k = PotentialEnergyParameters::get_bond_length_force_constant(S, bond).value();
    auto d_eq = PotentialEnergyParameters::get_equilibrium_bond_length(S, bond).value();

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
void
T_Molecular_potential_energy_bond_angle_hessian_harmonic<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Bond_angle_rep& angle, Matrix<FT>& hessian)const
{

    typename CovalentStructure::Particle_rep p = S.get_particle_rep(angle, 0);
    typename CovalentStructure::Particle_rep q = S.get_particle_rep(angle, 1);
    typename CovalentStructure::Particle_rep r = S.get_particle_rep(angle, 2);

    std::array<int,3> indexes = {S.get_model_position(p),S.get_model_position(q),S.get_model_position(r)};

    auto k_angle = PotentialEnergyParameters::get_bond_angle_force_constant(S,angle).value();
    auto theta0 = PotentialEnergyParameters::get_equilibrium_bond_angle(S,angle).value();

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
void
T_Molecular_potential_energy_bond_angle_hessian_Urey_Bradley<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Bond_angle_rep& angle, std::vector<Molar_energy_hessian_quantity>& hessian)const
{
    /*T_Molecular_covalent_structure_bond_length_hessian<ConformationType, CovalentStructure> bond_length_hessian;
      std::array<FT,6> g = bond_length_hessian(C, S, S.get_particle_rep(angle, 0), S.get_particle_rep(angle, 2));
      auto d = Internal_coordinates().get_distance(C, S, S.get_particle_rep(angle, 0), S.get_particle_rep(angle, 2))*Unit_system_traits::angstroms;
      auto k = PotentialEnergyParameters::get_Urey_Bradley_force_constant(S, angle);
      auto d0 = PotentialEnergyParameters::get_equilibrium_Urey_Bradley(S, angle);
      
      hessian[3*S.get_model_position(S.get_particle_rep(angle, 0))+0] += g[0]*2*k*(d - d0);
      hessian[3*S.get_model_position(S.get_particle_rep(angle, 0))+1] += g[1]*2*k*(d - d0);
      hessian[3*S.get_model_position(S.get_particle_rep(angle, 0))+2] += g[2]*2*k*(d - d0);
      hessian[3*S.get_model_position(S.get_particle_rep(angle, 2))+0] += g[3]*2*k*(d - d0);
      hessian[3*S.get_model_position(S.get_particle_rep(angle, 2))+1] += g[4]*2*k*(d - d0);
      hessian[3*S.get_model_position(S.get_particle_rep(angle, 2))+2] += g[5]*2*k*(d - d0);*/
}

template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
void
T_Molecular_potential_energy_torsion_angle_hessian_harmonic<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle, std::vector<Molar_energy_hessian_quantity>& hessian)const
{
    /*T_Molecular_covalent_structure_torsion_angle_hessian<ConformationType, CovalentStructure> torsion_angle_hessian;
      std::array<FT,12> g = torsion_angle_hessian(C, S, angle);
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
          hessian[3*S.get_model_position(S.get_particle_rep(angle, i))+j] += g[3*i+j]*k*(phi - phi0)*Unit_system_traits::radians/Unit_system_traits::angstroms;*/
}

template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
void
T_Molecular_potential_energy_torsion_angle_hessian_periodic<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle, Matrix<FT>& hessian)const
{

    typename CovalentStructure::Particle_rep p = S.get_particle_rep(angle, 0);
    typename CovalentStructure::Particle_rep q = S.get_particle_rep(angle, 1);
    typename CovalentStructure::Particle_rep r = S.get_particle_rep(angle, 2);
    typename CovalentStructure::Particle_rep s = S.get_particle_rep(angle, 3);

    std::array<int,4> indexes = {S.get_model_position(p),S.get_model_position(q),S.get_model_position(r),S.get_model_position(s)};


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

    FT phi = Internal_coordinates().get_torsion_angle(C, S, angle);
    //By convention :
    //-- if cis configuration, the angle should be close to 0
    //-- if trans configuration, the angle should be close to PI
    typename Internal_coordinates::Isomerism_type orientation = Internal_coordinates().get_cis_trans_orientation(C, S, angle);


    for(unsigned i = 0; i < PotentialEnergyParameters::get_torsion_angle_number_of_periods(S,angle);i++){
        auto params = PotentialEnergyParameters::get_torsion_angle_parameters(S,angle,i);
        FT pn = std::get<0>(params);
        auto phi0 = std::get<1>(params).value();
        auto k_torsion = std::get<2>(params).value();
        if(orientation == CGAL::sign(2*CGAL::abs(phi) - CGAL_PI)){

            if(phi>0){
                auto inter500 = -(-xj + xk)*(-yi + yj);
                auto inter499 = (-xj + xk)*(-yi + yj);
                auto inter498 = (-yj + yk)*(-zk + zl);
                auto inter497 = -(-xi + xj)*(-zj + zk);
                auto inter496 = -(-xj + xk)*(-zi + zj);
                auto inter495 = -(-xi + xj)*(-yj + yk);
                auto inter494 = (-xk + xl)*(-yj + yk);
                auto inter493 = -(-xj + xk)*(-yk + yl);
                auto inter492 = -(-xk + xl)*(-zj + zk);
                auto inter491 = (-xi + xj)*(-zj + zk);
                auto inter490 = -(-yj + yk)*(-zi + zj);
                auto inter489 = -(-yk + yl)*(-zj + zk);
                auto inter488 = -(-yi + yj)*(-zj + zk);
                auto inter487 = (-yk + yl)*(-zj + zk);
                auto inter486 = (-xk + xl)*(-zj + zk);
                auto inter485 = -(-xj + xk)*(-zk + zl);
                auto inter484 = -(-xk + xl)*(-yj + yk);
                auto inter483 = (-xi + xj)*(-yj + yk);
                auto inter482 = (-yj + yk)*(-zi + zj);
                auto inter481 = -(-yj + yk)*(-zk + zl);
                auto inter480 = (-xj + xk)*(-zi + zj);
                auto inter479 = (-yi + yj)*(-zj + zk);
                auto inter478 = (-xj + xk)*(-yk + yl);
                auto inter477 = (-xj + xk)*(-zk + zl);
                auto inter476 = -1.0L/2.0L*(xj - xk)*(2*xj - 2*xk) - 1.0L/2.0L*(-2*yj + 2*yk)*(-yj + yk);
                auto inter475 = -1.0L/2.0L*(yj - yk)*(2*yj - 2*yk) - 1.0L/2.0L*(-2*zj + 2*zk)*(-zj + zk);
                auto inter474 = inter479 + inter490;
                auto inter473 = inter483 + inter500;
                auto inter472 = inter489 + inter498;
                auto inter471 = inter478 + inter484;
                auto inter470 = -1.0L/2.0L*(-2*xj + 2*xk)*(-xj + xk) - 1.0L/2.0L*(zj - zk)*(2*zj - 2*zk);
                auto inter469 = inter485 + inter486;
                auto inter468 = inter480 + inter497;
                auto inter467 = -3.0L/2.0L*inter469*(-2*zk + 2*zl) - 3.0L/2.0L*inter471*(2*yk - 2*yl);
                auto inter466 = -1.0L/2.0L*inter469*(-2*xj + 2*xl) - 1.0L/2.0L*inter472*(2*yj - 2*yl);
                auto inter465 = inter468*(-zk + zl) + inter469*(zi - zk) + inter471*(-yi + yk) + inter473*(yk - yl);
                auto inter464 = -3.0L/2.0L*inter469*(2*xj - 2*xk) - 3.0L/2.0L*inter472*(-2*yj + 2*yk);
                auto inter463 = -3.0L/2.0L*inter469*(2*zj - 2*zl) - 3.0L/2.0L*inter471*(-2*yj + 2*yl);
                auto inter462 = inter468*(-xj + xl) + inter469*(xi - xj) + inter472*(-yi + yj) + inter474*(yj - yl);
                auto inter461 = -1.0L/2.0L*inter473*(2*xi - 2*xk) - 1.0L/2.0L*inter474*(-2*zi + 2*zk);
                auto inter460 = inter468*(xk - xl) + inter469*(-xi + xk) + inter472*(yi - yk) + inter474*(-yk + yl);
                auto inter459 = -1.0L/2.0L*inter468*(-2*zi + 2*zj) - 1.0L/2.0L*inter473*(2*yi - 2*yj);
                auto inter458 = inter468*(zj - zl) + inter469*(-zi + zj) + inter471*(yi - yj) + inter473*(-yj + yl);
                auto inter457 = -3.0L/2.0L*inter468*(2*zi - 2*zk) - 3.0L/2.0L*inter473*(-2*yi + 2*yk);
                auto inter456 = -3.0L/2.0L*inter471*(2*xj - 2*xl) - 3.0L/2.0L*inter472*(-2*zj + 2*zl);
                auto inter455 = -1.0L/2.0L*inter468*(2*xj - 2*xk) - 1.0L/2.0L*inter474*(-2*yj + 2*yk);
                auto inter454 = pow(inter469, 2) + pow(inter471, 2) + pow(inter472, 2);
                auto inter453 = inter468*inter469 + inter471*inter473 + inter472*inter474;
                auto inter452 = -1.0L/2.0L*inter468*(2*zi - 2*zk) - 1.0L/2.0L*inter473*(-2*yi + 2*yk);
                auto inter451 = -1.0L/2.0L*inter468*(2*xi - 2*xj) - 1.0L/2.0L*inter474*(-2*yi + 2*yj);
                auto inter450 = -3.0L/2.0L*inter469*(-2*xj + 2*xl) - 3.0L/2.0L*inter472*(2*yj - 2*yl);
                auto inter449 = -3.0L/2.0L*inter473*(-2*xi + 2*xj) - 3.0L/2.0L*inter474*(2*zi - 2*zj);
                auto inter448 = -3.0L/2.0L*inter473*(2*xi - 2*xk) - 3.0L/2.0L*inter474*(-2*zi + 2*zk);
                auto inter447 = -3.0L/2.0L*inter468*(-2*zi + 2*zj) - 3.0L/2.0L*inter473*(2*yi - 2*yj);
                auto inter446 = -3.0L/2.0L*inter468*(2*xj - 2*xk) - 3.0L/2.0L*inter474*(-2*yj + 2*yk);
                auto inter445 = -3.0L/2.0L*inter469*(2*xk - 2*xl) - 3.0L/2.0L*inter472*(-2*yk + 2*yl);
                auto inter444 = -1.0L/2.0L*inter471*(2*xj - 2*xl) - 1.0L/2.0L*inter472*(-2*zj + 2*zl);
                auto inter443 = -3.0L/2.0L*inter471*(-2*xj + 2*xk) - 3.0L/2.0L*inter472*(2*zj - 2*zk);
                auto inter442 = -3.0L/2.0L*inter469*(-2*zj + 2*zk) - 3.0L/2.0L*inter471*(2*yj - 2*yk);
                auto inter441 = -1.0L/2.0L*inter469*(2*xj - 2*xk) - 1.0L/2.0L*inter472*(-2*yj + 2*yk);
                auto inter440 = -3.0L/2.0L*inter471*(-2*xk + 2*xl) - 3.0L/2.0L*inter472*(2*zk - 2*zl);
                auto inter439 = -1.0L/2.0L*inter469*(2*xk - 2*xl) - 1.0L/2.0L*inter472*(-2*yk + 2*yl);
                auto inter438 = -3.0L/2.0L*inter468*(-2*xi + 2*xk) - 3.0L/2.0L*inter474*(2*yi - 2*yk);
                auto inter437 = inter471*(-xi + xj) + inter472*(zi - zj) + inter473*(xj - xl) + inter474*(-zj + zl);
                auto inter436 = inter471*(xi - xk) + inter472*(-zi + zk) + inter473*(-xk + xl) + inter474*(zk - zl);
                auto inter435 = -1.0L/2.0L*inter469*(-2*zj + 2*zk) - 1.0L/2.0L*inter471*(2*yj - 2*yk);
                auto inter434 = inter469*(-zj + zk) + inter471*(yj - yk);
                auto inter433 = -1.0L/2.0L*inter471*(-2*xk + 2*xl) - 1.0L/2.0L*inter472*(2*zk - 2*zl);
                auto inter432 = -1.0L/2.0L*inter469*(2*zj - 2*zl) - 1.0L/2.0L*inter471*(-2*yj + 2*yl);
                auto inter431 = inter468*(-zj + zk) + inter473*(yj - yk);
                auto inter430 = inter473*(-xj + xk) + inter474*(zj - zk);
                auto inter429 = -1.0L/2.0L*inter468*(-2*xi + 2*xk) - 1.0L/2.0L*inter474*(2*yi - 2*yk);
                auto inter428 = -1.0L/2.0L*inter473*(-2*xj + 2*xk) - 1.0L/2.0L*inter474*(2*zj - 2*zk);
                auto inter427 = -3.0L/2.0L*inter473*(-2*xj + 2*xk) - 3.0L/2.0L*inter474*(2*zj - 2*zk);
                auto inter426 = inter469*(xj - xk) + inter472*(-yj + yk);
                auto inter425 = -1.0L/2.0L*inter471*(-2*xj + 2*xk) - 1.0L/2.0L*inter472*(2*zj - 2*zk);
                auto inter424 = pow(inter468, 2) + pow(inter473, 2) + pow(inter474, 2);
                auto inter423 = inter471*(-xj + xk) + inter472*(zj - zk);
                auto inter422 = -1.0L/2.0L*inter473*(-2*xi + 2*xj) - 1.0L/2.0L*inter474*(2*zi - 2*zj);
                auto inter421 = inter468*(xj - xk) + inter474*(-yj + yk);
                auto inter420 = -3.0L/2.0L*inter468*(-2*zj + 2*zk) - 3.0L/2.0L*inter473*(2*yj - 2*yk);
                auto inter419 = -1.0L/2.0L*inter469*(-2*zk + 2*zl) - 1.0L/2.0L*inter471*(2*yk - 2*yl);
                auto inter418 = -3.0L/2.0L*inter468*(2*xi - 2*xj) - 3.0L/2.0L*inter474*(-2*yi + 2*yj);
                auto inter417 = -1.0L/2.0L*inter468*(-2*zj + 2*zk) - 1.0L/2.0L*inter473*(2*yj - 2*yk);
                auto inter416 = pow(inter424, -2);
                auto inter415 = pow(inter424, -1.0L/2.0L);
                auto inter414 = pow(inter424, -3.0L/2.0L);
                auto inter413 = 1.0/inter454;
                auto inter412 = pow(inter454, -2);
                auto inter411 = pow(inter424, -5.0L/2.0L);
                auto inter410 = 1.0/inter424;
                auto inter409 = pow(inter453, 2);
                auto inter408 = pow(inter454, -5.0L/2.0L);
                auto inter407 = pow(inter454, -1.0L/2.0L);
                auto inter406 = pow(inter454, -3.0L/2.0L);
                auto inter405 = inter407*inter414*inter434*inter455;
                auto inter404 = inter407*inter414*inter422*inter423;
                auto inter403 = inter406*inter414*inter432*inter451*inter453;
                auto inter402 = inter406*inter415*inter436*inter441;
                auto inter401 = inter407*inter414*inter451*inter460;
                auto inter400 = inter407*inter414*inter423*inter452;
                auto inter399 = inter407*inter415*(-xj + xk)*(yj - yk);
                auto inter398 = inter407*inter415*(inter479 + inter490 + (-yj + yk)*(zi - zj));
                auto inter397 = inter406*inter414*inter425*inter452*inter453;
                auto inter396 = inter407*inter414*inter430*inter459;
                auto inter395 = inter407*inter415*(inter477 + inter491 + inter492 + inter496 + (xi - xj)*(-zk + zl) + (-xj + xl)*(zi - zk));
                auto inter394 = inter406*inter414*inter435*inter453*inter459;
                auto inter393 = inter406*inter415*inter444*inter458;
                auto inter392 = inter407*inter414*inter423*inter461;
                auto inter391 = inter407*inter415*(inter478 + inter484 + (-xj + xk)*(-yj + yl));
                auto inter390 = inter406*inter415*inter419*inter462;
                auto inter389 = inter406*inter415*inter432*inter434;
                auto inter388 = inter407*inter415*((xi - xj)*(xj - xk) + (-yi + yj)*(-yj + yk));
                auto inter387 = inter406*inter415*inter423*inter439;
                auto inter386 = inter406*inter415*inter430*inter466;
                auto inter385 = inter407*inter414*inter430*inter452;
                auto inter384 = inter406*inter414*inter441*inter452*inter453;
                auto inter383 = inter406*inter415*inter419*inter430;
                auto inter382 = inter407*inter414*inter437*inter452;
                auto inter381 = inter407*inter415*(inter481 + inter487 + (yj - yl)*(zj - zk));
                auto inter380 = inter406*inter415*inter458*inter466;
                auto inter379 = inter407*inter414*inter426*inter452;
                auto inter378 = inter407*inter414*inter421*inter429;
                auto inter377 = inter407*inter415*(inter485 + inter486 + (-xj + xl)*(-zj + zk));
                auto inter376 = inter406*inter415*inter433*inter434;
                auto inter375 = inter407*inter414*inter417*inter423;
                auto inter374 = inter406*inter414*inter429*inter441*inter453;
                auto inter373 = inter407*inter414*inter426*inter461;
                auto inter372 = inter407*inter415*((-xi + xj)*(-xj + xk) + (zi - zj)*(zj - zk));
                auto inter371 = inter406*inter414*inter439*inter452*inter453;
                auto inter370 = inter407*inter415*((xj - xk)*(xk - xl) + (-yj + yk)*(-yk + yl));
                auto inter369 = inter406*inter414*inter428*inter432*inter453;
                auto inter368 = inter406*inter415*inter431*inter432;
                auto inter367 = inter406*inter414*inter419*inter453*inter455;
                auto inter366 = inter407*inter415*((-xj + xk)*(xj - xl) + (-zj + zl)*(zj - zk));
                auto inter365 = inter406*inter415*inter426*inter432;
                auto inter364 = inter407*inter414*inter422*inter460;
                auto inter363 = inter407*inter414*inter422*inter436;
                auto inter362 = inter407*inter414*inter421*inter452;
                auto inter361 = inter406*inter414*inter452*inter453*inter466;
                auto inter360 = inter407*inter414*inter421*inter451;
                auto inter359 = inter406*inter414*inter433*inter453*inter455;
                auto inter358 = inter406*inter415*inter441*inter462;
                auto inter357 = inter406*inter415*inter430*inter432;
                auto inter356 = inter406*inter415*inter432*inter462;
                auto inter355 = inter407*inter414*inter426*inter451;
                auto inter354 = inter406*inter414*inter422*inter453*inter466;
                auto inter353 = inter407*inter414*inter426*inter428;
                auto inter352 = inter407*inter415*(inter493 + inter494 + inter495 + inter499 + (xi - xk)*(-yj + yl) + (-xk + xl)*(yi - yj));
                auto inter351 = inter407*inter414*inter429*inter430;
                auto inter350 = inter406*inter415*inter419*inter423;
                auto inter349 = inter406*inter415*inter436*inter439;
                auto inter348 = inter407*inter414*inter452*inter462;
                auto inter347 = inter406*inter414*inter453*inter461*inter466;
                auto inter346 = inter406*inter415*inter435*inter460;
                auto inter345 = inter407*inter414*inter461*inter462;
                auto inter344 = inter406*inter415*inter425*inter436;
                auto inter343 = inter406*inter414*inter419*inter429*inter453;
                auto inter342 = inter407*inter414*inter426*inter429;
                auto inter341 = inter407*inter415*((-xj + xk)*(-xk + xl) + (zj - zk)*(zk - zl));
                auto inter340 = inter407*inter415*((yj - yk)*(yk - yl) + (-zj + zk)*(-zk + zl));
                auto inter339 = inter406*inter414*inter422*inter439*inter453;
                auto inter338 = inter406*inter414*inter428*inter433*inter453;
                auto inter337 = inter406*inter415*inter441*inter465;
                auto inter336 = inter407*inter414*inter455*inter465;
                auto inter335 = inter407*inter415*((-xi + xk)*(-xj + xl) + (xi - xj)*(xk - xl) + (-yi + yj)*(-yk + yl) + (yi - yk)*(yj - yl));
                auto inter334 = inter406*inter415*inter433*inter465;
                auto inter333 = inter407*inter414*inter421*inter459;
                auto inter332 = inter407*inter415*((-yj + yl)*(yj - yk) + (-zj + zk)*(zj - zl));
                auto inter331 = inter407*inter414*inter437*inter461;
                auto inter330 = inter407*inter415*(inter489 + inter498 + (-yj + yk)*(-zj + zl));
                auto inter329 = inter407*inter414*inter428*inter462;
                auto inter328 = inter406*inter415*inter421*inter432;
                auto inter327 = inter406*inter415*inter431*inter439;
                auto inter326 = inter407*inter414*inter417*inter436;
                auto inter325 = inter407*inter415*((xi - xk)*(-xj + xk) + (-zi + zk)*(zj - zk));
                auto inter324 = inter406*inter415*inter434*inter444;
                auto inter323 = inter406*inter415*inter419*inter437;
                auto inter322 = inter406*inter415*inter419*inter460;
                auto inter321 = inter406*inter415*inter421*inter435;
                auto inter320 = inter407*inter414*inter436*inter455;
                auto inter319 = inter407*inter415*(inter477 + inter492 + (xk - xl)*(-zj + zk));
                auto inter318 = inter406*inter414*inter419*inter453*inter461;
                auto inter317 = inter406*inter414*inter422*inter425*inter453;
                auto inter316 = inter406*inter415*inter436*inter444;
                auto inter315 = inter406*inter415*inter430*inter441;
                auto inter314 = inter406*inter414*inter441*inter453*inter461;
                auto inter313 = inter407*inter415*((xi - xk)*(yk - yl) + (-xk + xl)*(-yi + yk));
                auto inter312 = inter407*inter415*(inter482 + inter488 + (-yi + yj)*(zj - zk));
                auto inter311 = inter407*inter414*inter430*inter451;
                auto inter310 = inter406*inter414*inter432*inter452*inter453;
                auto inter309 = inter407*inter414*inter422*inter426;
                auto inter308 = inter407*inter414*inter423*inter429;
                auto inter307 = inter407*inter414*inter431*inter451;
                auto inter306 = inter406*inter415*inter425*inter431;
                auto inter305 = inter406*inter415*inter426*inter466;
                auto inter304 = inter407*inter414*inter434*inter459;
                auto inter303 = inter406*inter415*inter435*inter458;
                auto inter302 = inter407*inter415*(inter480 + inter497 + (xi - xj)*(-zj + zk));
                auto inter301 = inter407*inter414*inter422*inter465;
                auto inter300 = inter406*inter414*inter419*inter422*inter453;
                auto inter299 = inter407*inter414*inter417*inter437;
                auto inter298 = inter406*inter414*inter432*inter453*inter455;
                auto inter297 = inter407*inter415*((-yi + yk)*(yj - yk) + (zi - zk)*(-zj + zk));
                auto inter296 = inter406*inter415*inter435*inter462;
                auto inter295 = inter406*inter414*inter425*inter453*inter461;
                auto inter294 = inter406*inter415*inter431*inter444;
                auto inter293 = inter407*inter414*inter422*inter434;
                auto inter292 = inter407*inter414*inter437*inter451;
                auto inter291 = inter406*inter415*inter435*inter465;
                auto inter290 = inter406*inter414*inter429*inter453*inter466;
                auto inter289 = inter406*inter415*inter437*inter441;
                auto inter288 = inter406*inter414*inter439*inter453*inter455;
                auto inter287 = inter407*inter414*inter428*inter436;
                auto inter286 = inter407*inter415*(inter479 + inter489 + inter490 + inter498 + (-yi + yj)*(zk - zl) + (yj - yl)*(-zi + zk));
                auto inter285 = inter407*inter414*inter429*inter458;
                auto inter284 = inter407*inter414*inter429*inter436;
                auto inter283 = inter407*inter414*inter431*inter452;
                auto inter282 = inter406*inter415*inter465*inter466;
                auto inter281 = inter406*inter415*inter430*inter433;
                auto inter280 = inter407*inter415*(inter481 + inter482 + inter487 + inter488 + (yi - yk)*(-zj + zl) + (-yk + yl)*(zi - zj));
                auto inter279 = inter407*inter415*(inter495 + inter499 + (-xj + xk)*(-yi + yk));
                auto inter278 = inter406*inter415*inter435*inter436;
                auto inter277 = inter407*inter414*inter428*inter437;
                auto inter276 = inter407*inter415*((-xi + xk)*(xj - xk) + (yi - yk)*(-yj + yk));
                auto inter275 = inter406*inter415*inter437*inter439;
                auto inter274 = inter406*inter414*inter433*inter452*inter453;
                auto inter273 = inter406*inter414*inter433*inter453*inter459;
                auto inter272 = inter407*inter414*inter423*inter451;
                auto inter271 = inter407*inter414*inter434*inter461;
                auto inter270 = inter406*inter414*inter444*inter453*inter461;
                auto inter269 = inter406*inter415*inter425*inter458;
                auto inter268 = inter406*inter415*inter444*inter460;
                auto inter267 = inter406*inter415*inter421*inter444;
                auto inter266 = inter406*inter415*inter425*inter465;
                auto inter265 = inter406*inter415*inter431*inter441;
                auto inter264 = inter406*inter414*inter435*inter451*inter453;
                auto inter263 = inter407*inter415*(inter478 + inter483 + inter484 + inter500 + (-xi + xj)*(yk - yl) + (xj - xl)*(-yi + yk));
                auto inter262 = inter407*inter414*inter455*inter458;
                auto inter261 = inter406*inter414*inter444*inter452*inter453;
                auto inter260 = inter406*inter415*inter439*inter458;
                auto inter259 = inter407*inter415*((-xi + xj)*(-xk + xl) + (xi - xk)*(xj - xl) + (-zi + zk)*(-zj + zl) + (zi - zj)*(zk - zl));
                auto inter258 = inter407*inter415*((-xj + xl)*(xj - xk) + (-yj + yk)*(yj - yl));
                auto inter257 = inter406*inter414*inter453*inter459*inter466;
                auto inter256 = inter406*inter415*inter421*inter439;
                auto inter255 = inter406*inter415*inter441*inter460;
                auto inter254 = inter406*inter414*inter441*inter453*inter459;
                auto inter253 = inter406*inter415*inter421*inter425;
                auto inter252 = inter406*inter415*inter434*inter466;
                auto inter251 = inter407*inter414*inter417*inter462;
                auto inter250 = inter406*inter415*inter433*inter462;
                auto inter249 = inter407*inter415*(inter485 + inter486 + (xj - xk)*(-zk + zl));
                auto inter248 = inter406*inter415*inter430*inter439;
                auto inter247 = inter407*inter415*((-xi + xk)*(-zk + zl) + (xk - xl)*(zi - zk));
                auto inter246 = inter407*inter414*inter459*inter460;
                auto inter245 = inter407*inter415*((yi - yk)*(zk - zl) + (-yk + yl)*(-zi + zk));
                auto inter244 = inter407*inter414*inter421*inter461;
                auto inter243 = inter406*inter414*inter417*inter439*inter453;
                auto inter242 = inter406*inter415*inter444*inter462;
                auto inter241 = inter406*inter415*inter423*inter433;
                auto inter240 = inter406*inter415*inter426*inter439;
                auto inter239 = inter406*inter415*inter421*inter433;
                auto inter238 = inter407*inter414*inter459*inter465;
                auto inter237 = inter407*inter415*((-xi + xj)*(-yj + yl) + (xj - xl)*(yi - yj));
                auto inter236 = inter406*inter415*inter432*inter436;
                auto inter235 = inter406*inter415*inter436*inter466;
                auto inter234 = inter406*inter415*inter434*inter439;
                auto inter233 = inter407*inter414*inter459*inter462;
                auto inter232 = inter406*inter414*inter429*inter432*inter453;
                auto inter231 = inter407*inter414*inter423*inter459;
                auto inter230 = inter406*inter415*inter432*inter465;
                auto inter229 = inter407*inter414*inter421*inter422;
                auto inter228 = inter407*inter414*inter434*inter451;
                auto inter227 = inter406*inter414*inter439*inter451*inter453;
                auto inter226 = inter406*inter415*inter421*inter466;
                auto inter225 = inter407*inter414*inter429*inter434;
                auto inter224 = inter407*inter415*(xj - xk)*(-zj + zk);
                auto inter223 = inter406*inter415*inter419*inter421;
                auto inter222 = inter407*inter415*(inter478 + inter484 + (-xk + xl)*(yj - yk));
                auto inter221 = inter406*inter415*inter433*inter460;
                auto inter220 = inter406*inter414*inter439*inter453*inter459;
                auto inter219 = inter406*inter415*inter433*inter437;
                auto inter218 = inter407*inter414*inter428*inter434;
                auto inter217 = inter406*inter414*inter428*inter444*inter453;
                auto inter216 = inter407*inter415*(inter491 + inter496 + (-xi + xk)*(-zj + zk));
                auto inter215 = inter406*inter414*inter428*inter453*inter466;
                auto inter214 = inter406*inter415*inter425*inter437;
                auto inter213 = inter407*inter414*inter429*inter465;
                auto inter212 = inter406*inter415*inter439*inter465;
                auto inter211 = inter406*inter415*inter441*inter458;
                auto inter210 = inter407*inter415*(inter495 + inter499 + (-xi + xj)*(yj - yk));
                auto inter209 = inter407*inter414*inter458*inter461;
                auto inter208 = inter407*inter415*(inter477 + inter492 + (xj - xk)*(zj - zl));
                auto inter207 = inter407*inter414*inter426*inter459;
                auto inter206 = inter407*inter414*inter417*inter426;
                auto inter205 = inter406*inter414*inter425*inter429*inter453;
                auto inter204 = inter406*inter414*inter417*inter433*inter453;
                auto inter203 = inter407*inter415*((xi - xj)*(zj - zl) + (-xj + xl)*(-zi + zj));
                auto inter202 = inter407*inter414*inter428*inter465;
                auto inter201 = inter406*inter415*inter423*inter466;
                auto inter200 = inter406*inter414*inter422*inter435*inter453;
                auto inter199 = inter407*inter415*(-yj + yk)*(zj - zk);
                auto inter198 = inter407*inter414*inter451*inter465;
                auto inter197 = inter407*inter414*inter422*inter430;
                auto inter196 = inter407*inter414*inter455*inter462;
                auto inter195 = inter406*inter414*inter444*inter453*inter455;
                auto inter194 = inter406*inter415*inter435*inter437;
                auto inter193 = inter406*inter415*inter419*inter434;
                auto inter192 = inter406*inter415*inter423*inter432;
                auto inter191 = inter406*inter414*inter419*inter453*inter459;
                auto inter190 = inter406*inter415*inter437*inter466;
                auto inter189 = inter406*inter415*inter419*inter458;
                auto inter188 = inter406*inter415*inter426*inter444;
                auto inter187 = inter407*inter414*inter436*inter452;
                auto inter186 = inter407*inter415*(inter480 + inter497 + (xj - xk)*(zi - zk));
                auto inter185 = inter406*inter414*inter444*inter453*inter459;
                auto inter184 = inter407*inter414*inter461*inter465;
                auto inter183 = inter406*inter415*inter432*inter437;
                auto inter182 = inter406*inter415*inter432*inter460;
                auto inter181 = inter407*inter415*(inter491 + inter496 + (xj - xk)*(-zi + zj));
                auto inter180 = inter407*inter414*inter455*inter460;
                auto inter179 = inter407*inter414*inter429*inter437;
                auto inter178 = inter407*inter415*(inter480 + inter485 + inter486 + inter497 + (-xi + xk)*(zj - zl) + (xk - xl)*(-zi + zj));
                auto inter177 = inter407*inter414*inter436*inter459;
                auto inter176 = inter407*inter414*inter422*inter431;
                auto inter175 = inter407*inter414*inter417*inter458;
                auto inter174 = inter407*inter414*inter417*inter460;
                auto inter173 = inter406*inter415*inter439*inter462;
                auto inter172 = inter407*inter415*(inter482 + inter488 + (-yj + yk)*(-zi + zk));
                auto inter171 = inter406*inter415*inter460*inter466;
                auto inter170 = inter406*inter415*inter419*inter426;
                auto inter169 = inter407*inter414*inter452*inter458;
                auto inter168 = inter407*inter414*inter436*inter451;
                auto inter167 = inter407*inter415*((yi - yj)*(yj - yk) + (-zi + zj)*(-zj + zk));
                auto inter166 = inter406*inter414*inter439*inter453*inter461;
                auto inter165 = inter406*inter414*inter425*inter451*inter453;
                auto inter164 = inter406*inter414*inter417*inter432*inter453;
                auto inter163 = inter406*inter415*inter426*inter433;
                auto inter162 = inter406*inter415*inter430*inter444;
                auto inter161 = inter406*inter414*inter433*inter451*inter453;
                auto inter160 = inter406*inter415*inter431*inter433;
                auto inter159 = inter406*inter415*inter425*inter462;
                auto inter158 = inter406*inter414*inter429*inter444*inter453;
                auto inter157 = inter406*inter414*inter422*inter433*inter453;
                auto inter156 = inter406*inter414*inter435*inter452*inter453;
                auto inter155 = inter406*inter414*inter428*inter439*inter453;
                auto inter154 = inter407*inter415*((-yi + yk)*(-yj + yl) + (yi - yj)*(yk - yl) + (-zi + zj)*(-zk + zl) + (zi - zk)*(zj - zl));
                auto inter153 = inter406*inter414*inter422*inter441*inter453;
                auto inter152 = inter407*inter414*inter451*inter458;
                auto inter151 = inter406*inter414*inter432*inter453*inter461;
                auto inter150 = inter407*inter414*inter428*inter460;
                auto inter149 = inter406*inter414*inter429*inter435*inter453;
                auto inter148 = inter407*inter414*inter428*inter458;
                auto inter147 = inter406*inter414*inter441*inter451*inter453;
                auto inter146 = inter406*inter415*inter430*inter435;
                auto inter145 = inter407*inter415*((-yi + yj)*(-zj + zl) + (yj - yl)*(zi - zj));
                auto inter144 = inter407*inter415*(inter481 + inter487 + (-yj + yk)*(zk - zl));
                auto inter143 = inter406*inter415*inter419*inter431;
                auto inter142 = inter407*inter414*inter429*inter462;
                auto inter141 = inter407*inter414*inter437*inter455;
                auto inter140 = inter407*inter415*(inter483 + inter500 + (-xj + xk)*(yi - yj));
                auto inter139 = inter407*inter414*inter430*inter461;
                auto inter138 = inter406*inter414*inter444*inter451*inter453;
                auto inter137 = inter406*inter414*inter429*inter433*inter453;
                auto inter136 = inter406*inter414*inter417*inter453*inter466;
                auto inter135 = inter406*inter414*inter419*inter451*inter453;
                auto inter134 = inter407*inter415*(inter489 + inter498 + (-yk + yl)*(zj - zk));
                auto inter133 = inter407*inter415*(inter493 + inter494 + (xj - xl)*(yj - yk));
                auto inter132 = inter406*inter414*inter417*inter444*inter453;
                auto inter131 = inter406*inter415*inter431*inter466;
                auto inter130 = inter407*inter414*inter434*inter452;
                auto inter129 = inter407*inter414*inter431*inter461;
                auto inter128 = inter406*inter415*inter419*inter436;
                auto inter127 = inter407*inter414*inter429*inter431;
                auto inter126 = inter407*inter414*inter460*inter461;
                auto inter125 = inter406*inter415*inter433*inter458;
                auto inter124 = inter406*inter415*inter444*inter465;
                auto inter123 = inter407*inter414*inter431*inter459;
                auto inter122 = inter407*inter414*inter423*inter455;
                auto inter121 = inter407*inter415*(inter479 + inter490 + (yi - yk)*(zj - zk));
                auto inter120 = inter407*inter414*inter452*inter460;
                auto inter119 = inter407*inter414*inter422*inter462;
                auto inter118 = inter406*inter415*inter423*inter444;
                auto inter117 = inter406*inter414*inter435*inter453*inter461;
                auto inter116 = inter406*inter414*inter422*inter432*inter453;
                auto inter115 = inter406*inter414*inter453*inter455*inter466;
                auto inter114 = inter407*inter414*inter422*inter458;
                auto inter113 = inter407*inter414*inter417*inter465;
                auto inter112 = inter406*inter415*inter425*inter460;
                auto inter111 = inter406*inter414*inter425*inter453*inter459;
                auto inter110 = inter407*inter415*(inter493 + inter494 + (-xj + xk)*(yk - yl));
                auto inter109 = inter406*inter414*inter419*inter428*inter453;
                auto inter108 = inter407*inter414*inter437*inter459;
                auto inter107 = inter406*inter414*inter417*inter419*inter453;
                auto inter106 = inter407*inter415*(inter483 + inter500 + (xi - xk)*(yj - yk));
                auto inter105 = (1.0L/2.0L)*inter409*inter413*inter416*(-inter473*(-2*xj + 2*xk) - inter474*(2*zj - 2*zk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter471*(-xj + xk) + 2*inter472*(zj - zk));
                auto inter104 = inter407*inter414*inter453*inter455 + inter407*inter415*inter426;
                auto inter103 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter471*(-2*xk + 2*xl) - inter472*(2*zk - 2*zl)) + (1.0L/2.0L)*inter409*inter413*inter416*(-inter473*(2*xi - 2*xk) - inter474*(-2*zi + 2*zk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter471*(xi - xk) + 2*inter472*(-zi + zk) + 2*inter473*(-xk + xl) + 2*inter474*(zk - zl));
                auto inter102 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter469*(-2*xj + 2*xl) - inter472*(2*yj - 2*yl)) + (1.0L/2.0L)*inter409*inter413*inter416*(-inter468*(2*xi - 2*xj) - inter474*(-2*yi + 2*yj)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter468*(-xj + xl) + 2*inter469*(xi - xj) + 2*inter472*(-yi + yj) + 2*inter474*(yj - yl));
                auto inter101 = (1.0L/2.0L)*inter409*inter413*inter416*(-inter468*(-2*zj + 2*zk) - inter473*(2*yj - 2*yk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter469*(-zj + zk) + 2*inter471*(yj - yk));
                auto inter100 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter469*(2*xk - 2*xl) - inter472*(-2*yk + 2*yl)) + (1.0L/2.0L)*inter409*inter413*inter416*(-inter468*(-2*xi + 2*xk) - inter474*(2*yi - 2*yk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter468*(xk - xl) + 2*inter469*(-xi + xk) + 2*inter472*(yi - yk) + 2*inter474*(-yk + yl));
                auto inter99 = inter406*inter415*inter435*inter453 + inter407*inter415*inter431;
                auto inter98 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter469*(2*xj - 2*xk) - inter472*(-2*yj + 2*yk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter468*(xj - xk) + 2*inter474*(-yj + yk));
                auto inter97 = inter406*inter415*inter425*inter453 + inter407*inter415*inter430;
                auto inter96 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter469*(-2*zk + 2*zl) - inter471*(2*yk - 2*yl)) + (1.0L/2.0L)*inter409*inter413*inter416*(-inter468*(2*zi - 2*zk) - inter473*(-2*yi + 2*yk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter468*(-zk + zl) + 2*inter469*(zi - zk) + 2*inter471*(-yi + yk) + 2*inter473*(yk - yl));
                auto inter95 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter469*(2*zj - 2*zl) - inter471*(-2*yj + 2*yl)) + (1.0L/2.0L)*inter409*inter413*inter416*(-inter468*(-2*zi + 2*zj) - inter473*(2*yi - 2*yj)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter468*(zj - zl) + 2*inter469*(-zi + zj) + 2*inter471*(yi - yj) + 2*inter473*(-yj + yl));
                auto inter94 = inter407*inter414*inter428*inter453 + inter407*inter415*inter423;
                auto inter93 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter469*(-2*zj + 2*zk) - inter471*(2*yj - 2*yk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter468*(-zj + zk) + 2*inter473*(yj - yk));
                auto inter92 = inter407*inter414*inter417*inter453 + inter407*inter415*inter434;
                auto inter91 = inter406*inter415*inter441*inter453 + inter407*inter415*inter421;
                auto inter90 = -inter409*inter410*inter413 + 1;
                auto inter89 = inter406*inter415*inter433*inter453 + inter407*inter414*inter453*inter461 + inter407*inter415*inter436;
                auto inter88 = (1.0L/2.0L)*inter409*inter413*inter416*(-inter468*(2*xj - 2*xk) - inter474*(-2*yj + 2*yk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter469*(xj - xk) + 2*inter472*(-yj + yk));
                auto inter87 = inter406*inter415*inter432*inter453 + inter407*inter414*inter453*inter459 + inter407*inter415*inter458;
                auto inter86 = inter406*inter415*inter444*inter453 + inter407*inter414*inter422*inter453 + inter407*inter415*inter437;
                auto inter85 = inter406*inter415*inter419*inter453 + inter407*inter414*inter452*inter453 + inter407*inter415*inter465;
                auto inter84 = inter406*inter415*inter453*inter466 + inter407*inter414*inter451*inter453 + inter407*inter415*inter462;
                auto inter83 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter471*(-2*xj + 2*xk) - inter472*(2*zj - 2*zk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter473*(-xj + xk) + 2*inter474*(zj - zk));
                auto inter82 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter471*(2*xj - 2*xl) - inter472*(-2*zj + 2*zl)) + (1.0L/2.0L)*inter409*inter413*inter416*(-inter473*(-2*xi + 2*xj) - inter474*(2*zi - 2*zj)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter471*(-xi + xj) + 2*inter472*(zi - zj) + 2*inter473*(xj - xl) + 2*inter474*(-zj + zl));
                auto inter81 = inter406*inter415*inter439*inter453 + inter407*inter414*inter429*inter453 + inter407*inter415*inter460;
                auto inter80 = pow(inter90, -3.0L/2.0L);
                auto inter79 = 1.0/inter90;
                auto inter78 = pow(inter90, -1.0L/2.0L);
                auto inter77 = phi0 - pn*(CGAL_PI - acos(inter407*inter415*inter453));
                auto inter76 = cos(inter77);
                auto inter75 = sin(inter77);
                auto inter74 = inter75*inter78*k_torsion*pn*(inter199 + inter406*inter414*inter428*inter441*inter453 + inter406*inter415*inter423*inter441 + inter407*inter414*inter421*inter428);
                auto inter73 = -inter76*inter79*inter85*inter99*k_torsion*pow(pn, 2);
                auto inter72 = -inter76*inter79*inter84*inter91*k_torsion*pow(pn, 2);
                auto inter71 = inter75*inter78*k_torsion*pn*(inter199 + inter406*inter414*inter425*inter453*inter455 + inter406*inter415*inter425*inter426 + inter407*inter414*inter430*inter455);
                auto inter70 = -inter76*inter79*inter85*inter94*k_torsion*pow(pn, 2);
                auto inter69 = -inter76*inter79*inter87*inter91*k_torsion*pow(pn, 2);
                auto inter68 = -inter76*inter79*inter89*inter94*k_torsion*pow(pn, 2);
                auto inter67 = -inter76*inter79*inter92*inter99*k_torsion*pow(pn, 2);
                auto inter66 = -inter76*inter79*inter85*inter92*k_torsion*pow(pn, 2);
                auto inter65 = -inter76*inter79*inter92*inter97*k_torsion*pow(pn, 2);
                auto inter64 = -inter76*inter79*inter87*inter99*k_torsion*pow(pn, 2);
                auto inter63 = -inter76*inter79*inter87*inter97*k_torsion*pow(pn, 2);
                auto inter62 = -inter76*inter79*inter84*inter86*k_torsion*pow(pn, 2);
                auto inter61 = -inter76*inter79*inter85*inter89*k_torsion*pow(pn, 2);
                auto inter60 = inter75*inter78*k_torsion*pn*(inter406*inter414*inter417*inter435*inter453 + inter406*inter415*inter434*inter435 + inter407*inter414*inter417*inter431 + inter407*inter415*(pow(yj - yk, 2) + pow(-zj + zk, 2)));
                auto inter59 = -inter76*inter79*inter84*inter85*k_torsion*pow(pn, 2);
                auto inter58 = -inter76*inter79*inter86*inter94*k_torsion*pow(pn, 2);
                auto inter57 = inter75*inter78*k_torsion*pn*(inter406*inter414*inter425*inter428*inter453 + inter406*inter415*inter423*inter425 + inter407*inter414*inter428*inter430 + inter407*inter415*(pow(-xj + xk, 2) + pow(zj - zk, 2)));
                auto inter56 = -inter76*inter79*inter92*inter94*k_torsion*pow(pn, 2);
                auto inter55 = -inter76*inter79*inter84*inter94*k_torsion*pow(pn, 2);
                auto inter54 = -inter76*inter79*inter84*inter87*k_torsion*pow(pn, 2);
                auto inter53 = -inter104*inter76*inter79*inter84*k_torsion*pow(pn, 2);
                auto inter52 = -inter76*inter79*inter86*inter91*k_torsion*pow(pn, 2);
                auto inter51 = -inter76*inter79*inter87*inter94*k_torsion*pow(pn, 2);
                auto inter50 = -inter76*inter79*inter81*inter87*k_torsion*pow(pn, 2);
                auto inter49 = -inter104*inter76*inter79*inter86*k_torsion*pow(pn, 2);
                auto inter48 = -inter76*inter79*inter94*inter97*k_torsion*pow(pn, 2);
                auto inter47 = -inter76*inter79*inter81*inter97*k_torsion*pow(pn, 2);
                auto inter46 = -inter76*inter79*inter86*inter99*k_torsion*pow(pn, 2);
                auto inter45 = inter75*inter78*k_torsion*pn*(inter399 + inter406*inter414*inter428*inter435*inter453 + inter406*inter415*inter423*inter435 + inter407*inter414*inter428*inter431);
                auto inter44 = -inter76*inter79*inter81*inter99*k_torsion*pow(pn, 2);
                auto inter43 = -inter76*inter79*inter81*inter86*k_torsion*pow(pn, 2);
                auto inter42 = -inter76*inter79*inter84*inter99*k_torsion*pow(pn, 2);
                auto inter41 = -inter104*inter76*inter79*inter89*k_torsion*pow(pn, 2);
                auto inter40 = -inter76*inter79*inter97*inter99*k_torsion*pow(pn, 2);
                auto inter39 = -inter76*inter79*inter84*inter97*k_torsion*pow(pn, 2);
                auto inter38 = -inter104*inter76*inter79*inter87*k_torsion*pow(pn, 2);
                auto inter37 = -inter104*inter76*inter79*inter85*k_torsion*pow(pn, 2);
                auto inter36 = -inter104*inter76*inter79*inter92*k_torsion*pow(pn, 2);
                auto inter35 = -inter104*inter76*inter79*inter94*k_torsion*pow(pn, 2);
                auto inter34 = -inter76*inter79*inter81*inter92*k_torsion*pow(pn, 2);
                auto inter33 = -inter76*inter79*inter81*inter89*k_torsion*pow(pn, 2);
                auto inter32 = -inter76*inter79*inter81*inter91*k_torsion*pow(pn, 2);
                auto inter31 = -inter104*inter76*inter79*inter99*k_torsion*pow(pn, 2);
                auto inter30 = -inter76*inter79*inter91*inter97*k_torsion*pow(pn, 2);
                auto inter29 = -inter76*inter79*inter94*inter99*k_torsion*pow(pn, 2);
                auto inter28 = inter75*inter78*k_torsion*pn*(inter406*inter414*inter441*inter453*inter455 + inter406*inter415*inter426*inter441 + inter407*inter414*inter421*inter455 + inter407*inter415*(pow(xj - xk, 2) + pow(-yj + yk, 2)));
                auto inter27 = -inter76*inter79*inter87*inter89*k_torsion*pow(pn, 2);
                auto inter26 = -inter76*inter79*inter86*inter92*k_torsion*pow(pn, 2);
                auto inter25 = -inter76*inter79*inter89*inter91*k_torsion*pow(pn, 2);
                auto inter24 = -inter76*inter79*inter84*inter89*k_torsion*pow(pn, 2);
                auto inter23 = -inter76*inter79*inter91*inter94*k_torsion*pow(pn, 2);
                auto inter22 = inter75*inter78*k_torsion*pn*(inter399 + inter406*inter414*inter417*inter425*inter453 + inter406*inter415*inter425*inter434 + inter407*inter414*inter417*inter430);
                auto inter21 = -inter104*inter76*inter79*inter97*k_torsion*pow(pn, 2);
                auto inter20 = -inter76*inter79*inter81*inter94*k_torsion*pow(pn, 2);
                auto inter19 = -inter76*inter79*inter89*inter92*k_torsion*pow(pn, 2);
                auto inter18 = -inter76*inter79*inter86*inter89*k_torsion*pow(pn, 2);
                auto inter17 = -inter76*inter79*inter86*inter87*k_torsion*pow(pn, 2);
                auto inter16 = -inter76*inter79*inter91*inter92*k_torsion*pow(pn, 2);
                auto inter15 = -inter104*inter76*inter79*inter81*k_torsion*pow(pn, 2);
                auto inter14 = inter75*inter78*k_torsion*pn*(inter224 + inter406*inter414*inter435*inter453*inter455 + inter406*inter415*inter426*inter435 + inter407*inter414*inter431*inter455);
                auto inter13 = -inter76*inter79*inter81*inter84*k_torsion*pow(pn, 2);
                auto inter12 = -inter104*inter76*inter79*inter91*k_torsion*pow(pn, 2);
                auto inter11 = -inter76*inter79*inter85*inter97*k_torsion*pow(pn, 2);
                auto inter10 = inter75*inter78*k_torsion*pn*(inter224 + inter406*inter414*inter417*inter441*inter453 + inter406*inter415*inter434*inter441 + inter407*inter414*inter417*inter421);
                auto inter9 = -inter76*inter79*inter85*inter91*k_torsion*pow(pn, 2);
                auto inter8 = -inter76*inter79*inter81*inter85*k_torsion*pow(pn, 2);
                auto inter7 = -inter76*inter79*inter87*inter92*k_torsion*pow(pn, 2);
                auto inter6 = -inter76*inter79*inter85*inter87*k_torsion*pow(pn, 2);
                auto inter5 = -inter76*inter79*inter84*inter92*k_torsion*pow(pn, 2);
                auto inter4 = -inter76*inter79*inter89*inter97*k_torsion*pow(pn, 2);
                auto inter3 = -inter76*inter79*inter89*inter99*k_torsion*pow(pn, 2);
                auto inter2 = -inter76*inter79*inter85*inter86*k_torsion*pow(pn, 2);
                auto inter1 = -inter76*inter79*inter91*inter99*k_torsion*pow(pn, 2);
                auto inter0 = -inter76*inter79*inter86*inter97*k_torsion*pow(pn, 2);


                hessian.at(3*indexes[0]+0,3*indexes[0]+0) += inter101*inter75*inter80*inter92*k_torsion*pn + inter75*inter78*k_torsion*pn*(inter407*inter411*inter417*inter420*inter453 + 2*inter407*inter414*inter417*inter434 + inter407*inter414*inter453*inter475) - inter76*inter79*pow(inter92, 2)*k_torsion*pow(pn, 2);
                hessian.at(3*indexes[0]+0,3*indexes[0]+1) += inter105*inter75*inter80*inter92*k_torsion*pn + inter56 + inter75*inter78*k_torsion*pn*(inter218 + inter375 + inter407*inter411*inter417*inter427*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(-xj + xk)*(2*yj - 2*yk));
                hessian.at(3*indexes[0]+0,3*indexes[0]+2) += inter36 + inter75*inter78*k_torsion*pn*(inter206 + inter405 + inter407*inter411*inter417*inter446*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(xj - xk)*(-2*zj + 2*zk)) + inter75*inter80*inter88*inter92*k_torsion*pn;
                hessian.at(3*indexes[0]+1,3*indexes[0]+0) += inter101*inter75*inter80*inter94*k_torsion*pn + inter56 + inter75*inter78*k_torsion*pn*(inter218 + inter375 + inter407*inter411*inter420*inter428*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(-2*xj + 2*xk)*(yj - yk));
                hessian.at(3*indexes[0]+1,3*indexes[0]+1) += inter105*inter75*inter80*inter94*k_torsion*pn + inter75*inter78*k_torsion*pn*(inter407*inter411*inter427*inter428*inter453 + 2*inter407*inter414*inter423*inter428 + inter407*inter414*inter453*inter470) - inter76*inter79*pow(inter94, 2)*k_torsion*pow(pn, 2);
                hessian.at(3*indexes[0]+1,3*indexes[0]+2) += inter35 + inter75*inter78*k_torsion*pn*(inter122 + inter353 + inter407*inter411*inter428*inter446*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(-yj + yk)*(2*zj - 2*zk)) + inter75*inter80*inter88*inter94*k_torsion*pn;
                hessian.at(3*indexes[0]+2,3*indexes[0]+0) += inter101*inter104*inter75*inter80*k_torsion*pn + inter36 + inter75*inter78*k_torsion*pn*(inter206 + inter405 + inter407*inter411*inter420*inter453*inter455 - 1.0L/2.0L*inter407*inter414*inter453*(2*xj - 2*xk)*(-zj + zk));
                hessian.at(3*indexes[0]+2,3*indexes[0]+1) += inter104*inter105*inter75*inter80*k_torsion*pn + inter35 + inter75*inter78*k_torsion*pn*(inter122 + inter353 + inter407*inter411*inter427*inter453*inter455 - 1.0L/2.0L*inter407*inter414*inter453*(-2*yj + 2*yk)*(zj - zk));
                hessian.at(3*indexes[0]+2,3*indexes[0]+2) += -pow(inter104, 2)*inter76*inter79*k_torsion*pow(pn, 2) + inter104*inter75*inter80*inter88*k_torsion*pn + inter75*inter78*k_torsion*pn*(inter407*inter411*inter446*inter453*inter455 + 2*inter407*inter414*inter426*inter455 + inter407*inter414*inter453*inter476);
                hessian.at(3*indexes[0]+0,3*indexes[1]+0) += inter66 + inter75*inter78*k_torsion*pn*(inter107 + inter113 + inter130 + inter193 + inter340 + inter407*inter411*inter417*inter453*inter457 + inter407*inter414*inter453*(-1.0L/2.0L*(-yi + yk)*(2*yj - 2*yk) - 1.0L/2.0L*(zi - zk)*(-2*zj + 2*zk))) + inter75*inter80*inter92*inter96*k_torsion*pn;
                hessian.at(3*indexes[0]+0,3*indexes[1]+1) += inter103*inter75*inter80*inter92*k_torsion*pn + inter19 + inter75*inter78*k_torsion*pn*(inter204 + inter222 + inter271 + inter326 + inter376 + inter407*inter411*inter417*inter448*inter453 + inter407*inter414*inter453*(inter495 + inter499 - 1.0L/2.0L*(xi - xk)*(2*yj - 2*yk)));
                hessian.at(3*indexes[0]+0,3*indexes[1]+2) += inter100*inter75*inter80*inter92*k_torsion*pn + inter34 + inter75*inter78*k_torsion*pn*(inter174 + inter225 + inter234 + inter243 + inter319 + inter407*inter411*inter417*inter438*inter453 + inter407*inter414*inter453*(inter480 + inter497 - 1.0L/2.0L*(-xi + xk)*(-2*zj + 2*zk)));
                hessian.at(3*indexes[0]+1,3*indexes[1]+0) += inter70 + inter75*inter78*k_torsion*pn*(inter109 + inter110 + inter202 + inter350 + inter400 + inter407*inter411*inter428*inter453*inter457 + inter407*inter414*inter453*(inter483 + inter500 - 1.0L/2.0L*(-2*xj + 2*xk)*(-yi + yk))) + inter75*inter80*inter94*inter96*k_torsion*pn;
                hessian.at(3*indexes[0]+1,3*indexes[1]+1) += inter103*inter75*inter80*inter94*k_torsion*pn + inter68 + inter75*inter78*k_torsion*pn*(inter241 + inter287 + inter338 + inter341 + inter392 + inter407*inter411*inter428*inter448*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(xi - xk)*(-2*xj + 2*xk) - 1.0L/2.0L*(-zi + zk)*(2*zj - 2*zk)));
                hessian.at(3*indexes[0]+1,3*indexes[1]+2) += inter100*inter75*inter80*inter94*k_torsion*pn + inter20 + inter75*inter78*k_torsion*pn*(inter134 + inter150 + inter155 + inter308 + inter387 + inter407*inter411*inter428*inter438*inter453 + inter407*inter414*inter453*(inter482 + inter488 - 1.0L/2.0L*(yi - yk)*(2*zj - 2*zk)));
                hessian.at(3*indexes[0]+2,3*indexes[1]+0) += inter104*inter75*inter80*inter96*k_torsion*pn + inter37 + inter75*inter78*k_torsion*pn*(inter170 + inter249 + inter336 + inter367 + inter379 + inter407*inter411*inter453*inter455*inter457 + inter407*inter414*inter453*(inter491 + inter496 - 1.0L/2.0L*(2*xj - 2*xk)*(zi - zk)));
                hessian.at(3*indexes[0]+2,3*indexes[1]+1) += inter103*inter104*inter75*inter80*k_torsion*pn + inter41 + inter75*inter78*k_torsion*pn*(inter144 + inter163 + inter320 + inter359 + inter373 + inter407*inter411*inter448*inter453*inter455 + inter407*inter414*inter453*(inter479 + inter490 - 1.0L/2.0L*(-2*yj + 2*yk)*(-zi + zk)));
                hessian.at(3*indexes[0]+2,3*indexes[1]+2) += inter100*inter104*inter75*inter80*k_torsion*pn + inter15 + inter75*inter78*k_torsion*pn*(inter180 + inter240 + inter288 + inter342 + inter370 + inter407*inter411*inter438*inter453*inter455 + inter407*inter414*inter453*(-1.0L/2.0L*(-xi + xk)*(2*xj - 2*xk) - 1.0L/2.0L*(yi - yk)*(-2*yj + 2*yk)));
                hessian.at(3*indexes[0]+0,3*indexes[2]+0) += inter7 + inter75*inter78*k_torsion*pn*(inter164 + inter175 + inter304 + inter332 + inter389 + inter407*inter411*inter417*inter447*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(yi - yj)*(2*yj - 2*yk) - 1.0L/2.0L*(-zi + zj)*(-2*zj + 2*zk))) + inter75*inter80*inter92*inter95*k_torsion*pn;
                hessian.at(3*indexes[0]+0,3*indexes[2]+1) += inter26 + inter75*inter78*k_torsion*pn*(inter132 + inter133 + inter293 + inter299 + inter324 + inter407*inter411*inter417*inter449*inter453 + inter407*inter414*inter453*(inter483 + inter500 - 1.0L/2.0L*(-xi + xj)*(2*yj - 2*yk))) + inter75*inter80*inter82*inter92*k_torsion*pn;
                hessian.at(3*indexes[0]+0,3*indexes[2]+2) += inter102*inter75*inter80*inter92*k_torsion*pn + inter5 + inter75*inter78*k_torsion*pn*(inter136 + inter228 + inter251 + inter252 + inter377 + inter407*inter411*inter417*inter418*inter453 + inter407*inter414*inter453*(inter491 + inter496 - 1.0L/2.0L*(xi - xj)*(-2*zj + 2*zk)));
                hessian.at(3*indexes[0]+1,3*indexes[2]+0) += inter51 + inter75*inter78*k_torsion*pn*(inter148 + inter192 + inter231 + inter369 + inter391 + inter407*inter411*inter428*inter447*inter453 + inter407*inter414*inter453*(inter495 + inter499 - 1.0L/2.0L*(-2*xj + 2*xk)*(yi - yj))) + inter75*inter80*inter94*inter95*k_torsion*pn;
                hessian.at(3*indexes[0]+1,3*indexes[2]+1) += inter58 + inter75*inter78*k_torsion*pn*(inter118 + inter217 + inter277 + inter366 + inter404 + inter407*inter411*inter428*inter449*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(-xi + xj)*(-2*xj + 2*xk) - 1.0L/2.0L*(zi - zj)*(2*zj - 2*zk))) + inter75*inter80*inter82*inter94*k_torsion*pn;
                hessian.at(3*indexes[0]+1,3*indexes[2]+2) += inter102*inter75*inter80*inter94*k_torsion*pn + inter55 + inter75*inter78*k_torsion*pn*(inter201 + inter215 + inter272 + inter329 + inter381 + inter407*inter411*inter418*inter428*inter453 + inter407*inter414*inter453*(inter479 + inter490 - 1.0L/2.0L*(-yi + yj)*(2*zj - 2*zk)));
                hessian.at(3*indexes[0]+2,3*indexes[2]+0) += inter104*inter75*inter80*inter95*k_torsion*pn + inter38 + inter75*inter78*k_torsion*pn*(inter207 + inter208 + inter262 + inter298 + inter365 + inter407*inter411*inter447*inter453*inter455 + inter407*inter414*inter453*(inter480 + inter497 - 1.0L/2.0L*(2*xj - 2*xk)*(-zi + zj)));
                hessian.at(3*indexes[0]+2,3*indexes[2]+1) += inter104*inter75*inter80*inter82*k_torsion*pn + inter49 + inter75*inter78*k_torsion*pn*(inter141 + inter188 + inter195 + inter309 + inter330 + inter407*inter411*inter449*inter453*inter455 + inter407*inter414*inter453*(inter482 + inter488 - 1.0L/2.0L*(-2*yj + 2*yk)*(zi - zj)));
                hessian.at(3*indexes[0]+2,3*indexes[2]+2) += inter102*inter104*inter75*inter80*k_torsion*pn + inter53 + inter75*inter78*k_torsion*pn*(inter115 + inter196 + inter258 + inter305 + inter355 + inter407*inter411*inter418*inter453*inter455 + inter407*inter414*inter453*(-1.0L/2.0L*(xi - xj)*(2*xj - 2*xk) - 1.0L/2.0L*(-yi + yj)*(-2*yj + 2*yk)));
                hessian.at(3*indexes[0]+0,3*indexes[3]+0) += inter60 + inter67 + inter75*inter80*inter92*inter93*k_torsion*pn;
                hessian.at(3*indexes[0]+0,3*indexes[3]+1) += inter22 + inter65 + inter75*inter80*inter83*inter92*k_torsion*pn;
                hessian.at(3*indexes[0]+0,3*indexes[3]+2) += inter10 + inter16 + inter75*inter80*inter92*inter98*k_torsion*pn;
                hessian.at(3*indexes[0]+1,3*indexes[3]+0) += inter29 + inter45 + inter75*inter80*inter93*inter94*k_torsion*pn;
                hessian.at(3*indexes[0]+1,3*indexes[3]+1) += inter48 + inter57 + inter75*inter80*inter83*inter94*k_torsion*pn;
                hessian.at(3*indexes[0]+1,3*indexes[3]+2) += inter23 + inter74 + inter75*inter80*inter94*inter98*k_torsion*pn;
                hessian.at(3*indexes[0]+2,3*indexes[3]+0) += inter104*inter75*inter80*inter93*k_torsion*pn + inter14 + inter31;
                hessian.at(3*indexes[0]+2,3*indexes[3]+1) += inter104*inter75*inter80*inter83*k_torsion*pn + inter21 + inter71;
                hessian.at(3*indexes[0]+2,3*indexes[3]+2) += inter104*inter75*inter80*inter98*k_torsion*pn + inter12 + inter28;
                hessian.at(3*indexes[1]+0,3*indexes[0]+0) += inter101*inter75*inter80*inter85*k_torsion*pn + inter66 + inter75*inter78*k_torsion*pn*(inter107 + inter113 + inter130 + inter193 + inter340 + inter407*inter411*inter420*inter452*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*yi + 2*yk)*(yj - yk) - 1.0L/2.0L*(2*zi - 2*zk)*(-zj + zk)));
                hessian.at(3*indexes[1]+0,3*indexes[0]+1) += inter105*inter75*inter80*inter85*k_torsion*pn + inter70 + inter75*inter78*k_torsion*pn*(inter109 + inter110 + inter202 + inter350 + inter400 + inter407*inter411*inter427*inter452*inter453 + inter407*inter414*inter453*(inter483 + inter500 - 1.0L/2.0L*(-xj + xk)*(-2*yi + 2*yk)));
                hessian.at(3*indexes[1]+0,3*indexes[0]+2) += inter37 + inter75*inter78*k_torsion*pn*(inter170 + inter249 + inter336 + inter367 + inter379 + inter407*inter411*inter446*inter452*inter453 + inter407*inter414*inter453*(inter491 + inter496 - 1.0L/2.0L*(xj - xk)*(2*zi - 2*zk))) + inter75*inter80*inter85*inter88*k_torsion*pn;
                hessian.at(3*indexes[1]+1,3*indexes[0]+0) += inter101*inter75*inter80*inter89*k_torsion*pn + inter19 + inter75*inter78*k_torsion*pn*(inter204 + inter222 + inter271 + inter326 + inter376 + inter407*inter411*inter420*inter453*inter461 + inter407*inter414*inter453*(inter495 + inter499 - 1.0L/2.0L*(2*xi - 2*xk)*(yj - yk)));
                hessian.at(3*indexes[1]+1,3*indexes[0]+1) += inter105*inter75*inter80*inter89*k_torsion*pn + inter68 + inter75*inter78*k_torsion*pn*(inter241 + inter287 + inter338 + inter341 + inter392 + inter407*inter411*inter427*inter453*inter461 + inter407*inter414*inter453*(-1.0L/2.0L*(2*xi - 2*xk)*(-xj + xk) - 1.0L/2.0L*(-2*zi + 2*zk)*(zj - zk)));
                hessian.at(3*indexes[1]+1,3*indexes[0]+2) += inter41 + inter75*inter78*k_torsion*pn*(inter144 + inter163 + inter320 + inter359 + inter373 + inter407*inter411*inter446*inter453*inter461 + inter407*inter414*inter453*(inter479 + inter490 - 1.0L/2.0L*(-yj + yk)*(-2*zi + 2*zk))) + inter75*inter80*inter88*inter89*k_torsion*pn;
                hessian.at(3*indexes[1]+2,3*indexes[0]+0) += inter101*inter75*inter80*inter81*k_torsion*pn + inter34 + inter75*inter78*k_torsion*pn*(inter174 + inter225 + inter234 + inter243 + inter319 + inter407*inter411*inter420*inter429*inter453 + inter407*inter414*inter453*(inter480 + inter497 - 1.0L/2.0L*(-2*xi + 2*xk)*(-zj + zk)));
                hessian.at(3*indexes[1]+2,3*indexes[0]+1) += inter105*inter75*inter80*inter81*k_torsion*pn + inter20 + inter75*inter78*k_torsion*pn*(inter134 + inter150 + inter155 + inter308 + inter387 + inter407*inter411*inter427*inter429*inter453 + inter407*inter414*inter453*(inter482 + inter488 - 1.0L/2.0L*(2*yi - 2*yk)*(zj - zk)));
                hessian.at(3*indexes[1]+2,3*indexes[0]+2) += inter15 + inter75*inter78*k_torsion*pn*(inter180 + inter240 + inter288 + inter342 + inter370 + inter407*inter411*inter429*inter446*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*xi + 2*xk)*(xj - xk) - 1.0L/2.0L*(2*yi - 2*yk)*(-yj + yk))) + inter75*inter80*inter81*inter88*k_torsion*pn;
                hessian.at(3*indexes[1]+0,3*indexes[1]+0) += inter75*inter78*k_torsion*pn*(2*inter406*inter414*inter419*inter452*inter453 + 2*inter406*inter415*inter419*inter465 + inter406*inter415*inter453*(-1.0L/2.0L*(yk - yl)*(2*yk - 2*yl) - 1.0L/2.0L*(-2*zk + 2*zl)*(-zk + zl)) + inter407*inter411*inter452*inter453*inter457 + 2*inter407*inter414*inter452*inter465 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*yi + 2*yk)*(-yi + yk) - 1.0L/2.0L*(zi - zk)*(2*zi - 2*zk)) + inter407*inter415*(2*(-yi + yk)*(yk - yl) + 2*(zi - zk)*(-zk + zl)) + inter408*inter415*inter419*inter453*inter467) + inter75*inter80*inter85*inter96*k_torsion*pn - inter76*inter79*pow(inter85, 2)*k_torsion*pow(pn, 2);
                hessian.at(3*indexes[1]+0,3*indexes[1]+1) += inter103*inter75*inter80*inter85*k_torsion*pn + inter61 + inter75*inter78*k_torsion*pn*(inter128 + inter184 + inter187 + inter274 + inter313 + inter318 + inter334 - 1.0L/2.0L*inter406*inter415*inter453*(-xk + xl)*(2*yk - 2*yl) + inter407*inter411*inter448*inter452*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(xi - xk)*(-2*yi + 2*yk) + inter408*inter415*inter419*inter440*inter453);
                hessian.at(3*indexes[1]+0,3*indexes[1]+2) += inter100*inter75*inter80*inter85*k_torsion*pn + inter75*inter78*k_torsion*pn*(inter120 + inter212 + inter213 + inter247 + inter322 + inter343 + inter371 - 1.0L/2.0L*inter406*inter415*inter453*(xk - xl)*(-2*zk + 2*zl) + inter407*inter411*inter438*inter452*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(-xi + xk)*(2*zi - 2*zk) + inter408*inter415*inter419*inter445*inter453) + inter8;
                hessian.at(3*indexes[1]+1,3*indexes[1]+0) += inter61 + inter75*inter78*k_torsion*pn*(inter128 + inter184 + inter187 + inter274 + inter313 + inter318 + inter334 - 1.0L/2.0L*inter406*inter415*inter453*(-2*xk + 2*xl)*(yk - yl) + inter407*inter411*inter453*inter457*inter461 - 1.0L/2.0L*inter407*inter414*inter453*(2*xi - 2*xk)*(-yi + yk) + inter408*inter415*inter433*inter453*inter467) + inter75*inter80*inter89*inter96*k_torsion*pn;
                hessian.at(3*indexes[1]+1,3*indexes[1]+1) += inter103*inter75*inter80*inter89*k_torsion*pn + inter75*inter78*k_torsion*pn*(2*inter406*inter414*inter433*inter453*inter461 + 2*inter406*inter415*inter433*inter436 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*xk + 2*xl)*(-xk + xl) - 1.0L/2.0L*(zk - zl)*(2*zk - 2*zl)) + inter407*inter411*inter448*inter453*inter461 + 2*inter407*inter414*inter436*inter461 + inter407*inter414*inter453*(-1.0L/2.0L*(xi - xk)*(2*xi - 2*xk) - 1.0L/2.0L*(-2*zi + 2*zk)*(-zi + zk)) + inter407*inter415*(2*(xi - xk)*(-xk + xl) + 2*(-zi + zk)*(zk - zl)) + inter408*inter415*inter433*inter440*inter453) - inter76*inter79*pow(inter89, 2)*k_torsion*pow(pn, 2);
                hessian.at(3*indexes[1]+1,3*indexes[1]+2) += inter100*inter75*inter80*inter89*k_torsion*pn + inter33 + inter75*inter78*k_torsion*pn*(inter126 + inter137 + inter166 + inter221 + inter245 + inter284 + inter349 - 1.0L/2.0L*inter406*inter415*inter453*(-yk + yl)*(2*zk - 2*zl) + inter407*inter411*inter438*inter453*inter461 - 1.0L/2.0L*inter407*inter414*inter453*(yi - yk)*(-2*zi + 2*zk) + inter408*inter415*inter433*inter445*inter453);
                hessian.at(3*indexes[1]+2,3*indexes[1]+0) += inter75*inter78*k_torsion*pn*(inter120 + inter212 + inter213 + inter247 + inter322 + inter343 + inter371 - 1.0L/2.0L*inter406*inter415*inter453*(2*xk - 2*xl)*(-zk + zl) + inter407*inter411*inter429*inter453*inter457 - 1.0L/2.0L*inter407*inter414*inter453*(-2*xi + 2*xk)*(zi - zk) + inter408*inter415*inter439*inter453*inter467) + inter75*inter80*inter81*inter96*k_torsion*pn + inter8;
                hessian.at(3*indexes[1]+2,3*indexes[1]+1) += inter103*inter75*inter80*inter81*k_torsion*pn + inter33 + inter75*inter78*k_torsion*pn*(inter126 + inter137 + inter166 + inter221 + inter245 + inter284 + inter349 - 1.0L/2.0L*inter406*inter415*inter453*(-2*yk + 2*yl)*(zk - zl) + inter407*inter411*inter429*inter448*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(2*yi - 2*yk)*(-zi + zk) + inter408*inter415*inter439*inter440*inter453);
                hessian.at(3*indexes[1]+2,3*indexes[1]+2) += inter100*inter75*inter80*inter81*k_torsion*pn + inter75*inter78*k_torsion*pn*(2*inter406*inter414*inter429*inter439*inter453 + 2*inter406*inter415*inter439*inter460 + inter406*inter415*inter453*(-1.0L/2.0L*(xk - xl)*(2*xk - 2*xl) - 1.0L/2.0L*(-2*yk + 2*yl)*(-yk + yl)) + inter407*inter411*inter429*inter438*inter453 + 2*inter407*inter414*inter429*inter460 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*xi + 2*xk)*(-xi + xk) - 1.0L/2.0L*(yi - yk)*(2*yi - 2*yk)) + inter407*inter415*(2*(-xi + xk)*(xk - xl) + 2*(yi - yk)*(-yk + yl)) + inter408*inter415*inter439*inter445*inter453) - inter76*inter79*pow(inter81, 2)*k_torsion*pow(pn, 2);
                hessian.at(3*indexes[1]+0,3*indexes[2]+0) += inter6 + inter75*inter78*k_torsion*pn*(inter154 + inter169 + inter189 + inter191 + inter230 + inter238 + inter310 + inter406*inter415*inter453*(-1.0L/2.0L*(-yj + yl)*(2*yk - 2*yl) - 1.0L/2.0L*(zj - zl)*(-2*zk + 2*zl)) + inter407*inter411*inter447*inter452*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*yi + 2*yk)*(yi - yj) - 1.0L/2.0L*(-zi + zj)*(2*zi - 2*zk)) + inter408*inter415*inter419*inter453*inter463) + inter75*inter80*inter85*inter95*k_torsion*pn;
                hessian.at(3*indexes[1]+0,3*indexes[2]+1) += inter2 + inter75*inter78*k_torsion*pn*(inter124 + inter261 + inter263 + inter300 + inter301 + inter323 + inter382 + inter406*inter415*inter453*(inter493 + inter494 - 1.0L/2.0L*(xj - xl)*(2*yk - 2*yl)) + inter407*inter411*inter449*inter452*inter453 + inter407*inter414*inter453*(inter495 + inter499 - 1.0L/2.0L*(-xi + xj)*(-2*yi + 2*yk)) + inter408*inter415*inter419*inter453*inter456) + inter75*inter80*inter82*inter85*k_torsion*pn;
                hessian.at(3*indexes[1]+0,3*indexes[2]+2) += inter102*inter75*inter80*inter85*k_torsion*pn + inter59 + inter75*inter78*k_torsion*pn*(inter135 + inter198 + inter282 + inter348 + inter361 + inter390 + inter395 + inter406*inter415*inter453*(inter485 + inter486 - 1.0L/2.0L*(-xj + xl)*(-2*zk + 2*zl)) + inter407*inter411*inter418*inter452*inter453 + inter407*inter414*inter453*(inter480 + inter497 - 1.0L/2.0L*(xi - xj)*(2*zi - 2*zk)) + inter408*inter415*inter419*inter450*inter453);
                hessian.at(3*indexes[1]+1,3*indexes[2]+0) += inter27 + inter75*inter78*k_torsion*pn*(inter125 + inter151 + inter177 + inter209 + inter236 + inter273 + inter352 + inter406*inter415*inter453*(inter478 + inter484 - 1.0L/2.0L*(-2*xk + 2*xl)*(-yj + yl)) + inter407*inter411*inter447*inter453*inter461 + inter407*inter414*inter453*(inter483 + inter500 - 1.0L/2.0L*(2*xi - 2*xk)*(yi - yj)) + inter408*inter415*inter433*inter453*inter463) + inter75*inter80*inter89*inter95*k_torsion*pn;
                hessian.at(3*indexes[1]+1,3*indexes[2]+1) += inter18 + inter75*inter78*k_torsion*pn*(inter157 + inter219 + inter259 + inter270 + inter316 + inter331 + inter363 + inter406*inter415*inter453*(-1.0L/2.0L*(xj - xl)*(-2*xk + 2*xl) - 1.0L/2.0L*(-zj + zl)*(2*zk - 2*zl)) + inter407*inter411*inter449*inter453*inter461 + inter407*inter414*inter453*(-1.0L/2.0L*(-xi + xj)*(2*xi - 2*xk) - 1.0L/2.0L*(-2*zi + 2*zk)*(zi - zj)) + inter408*inter415*inter433*inter453*inter456) + inter75*inter80*inter82*inter89*k_torsion*pn;
                hessian.at(3*indexes[1]+1,3*indexes[2]+2) += inter102*inter75*inter80*inter89*k_torsion*pn + inter24 + inter75*inter78*k_torsion*pn*(inter161 + inter168 + inter235 + inter250 + inter286 + inter345 + inter347 + inter406*inter415*inter453*(inter481 + inter487 - 1.0L/2.0L*(yj - yl)*(2*zk - 2*zl)) + inter407*inter411*inter418*inter453*inter461 + inter407*inter414*inter453*(inter482 + inter488 - 1.0L/2.0L*(-yi + yj)*(-2*zi + 2*zk)) + inter408*inter415*inter433*inter450*inter453);
                hessian.at(3*indexes[1]+2,3*indexes[2]+0) += inter50 + inter75*inter78*k_torsion*pn*(inter178 + inter182 + inter220 + inter232 + inter246 + inter260 + inter285 + inter406*inter415*inter453*(inter477 + inter492 - 1.0L/2.0L*(2*xk - 2*xl)*(zj - zl)) + inter407*inter411*inter429*inter447*inter453 + inter407*inter414*inter453*(inter491 + inter496 - 1.0L/2.0L*(-2*xi + 2*xk)*(-zi + zj)) + inter408*inter415*inter439*inter453*inter463) + inter75*inter80*inter81*inter95*k_torsion*pn;
                hessian.at(3*indexes[1]+2,3*indexes[2]+1) += inter43 + inter75*inter78*k_torsion*pn*(inter158 + inter179 + inter268 + inter275 + inter280 + inter339 + inter364 + inter406*inter415*inter453*(inter489 + inter498 - 1.0L/2.0L*(-2*yk + 2*yl)*(-zj + zl)) + inter407*inter411*inter429*inter449*inter453 + inter407*inter414*inter453*(inter479 + inter490 - 1.0L/2.0L*(2*yi - 2*yk)*(zi - zj)) + inter408*inter415*inter439*inter453*inter456) + inter75*inter80*inter81*inter82*k_torsion*pn;
                hessian.at(3*indexes[1]+2,3*indexes[2]+2) += inter102*inter75*inter80*inter81*k_torsion*pn + inter13 + inter75*inter78*k_torsion*pn*(inter142 + inter171 + inter173 + inter227 + inter290 + inter335 + inter401 + inter406*inter415*inter453*(-1.0L/2.0L*(-xj + xl)*(2*xk - 2*xl) - 1.0L/2.0L*(yj - yl)*(-2*yk + 2*yl)) + inter407*inter411*inter418*inter429*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*xi + 2*xk)*(xi - xj) - 1.0L/2.0L*(-yi + yj)*(2*yi - 2*yk)) + inter408*inter415*inter439*inter450*inter453);
                hessian.at(3*indexes[1]+0,3*indexes[3]+0) += inter73 + inter75*inter78*k_torsion*pn*(inter143 + inter156 + inter283 + inter291 + inter297 + inter406*inter415*inter453*(-1.0L/2.0L*(yj - yk)*(2*yk - 2*yl) - 1.0L/2.0L*(-zj + zk)*(-2*zk + 2*zl)) + inter408*inter415*inter419*inter442*inter453) + inter75*inter80*inter85*inter93*k_torsion*pn;
                hessian.at(3*indexes[1]+0,3*indexes[3]+1) += inter11 + inter75*inter78*k_torsion*pn*(inter266 + inter279 + inter383 + inter385 + inter397 + inter406*inter415*inter453*(inter478 + inter484 - 1.0L/2.0L*(-xj + xk)*(2*yk - 2*yl)) + inter408*inter415*inter419*inter443*inter453) + inter75*inter80*inter83*inter85*k_torsion*pn;
                hessian.at(3*indexes[1]+0,3*indexes[3]+2) += inter75*inter78*k_torsion*pn*(inter186 + inter223 + inter337 + inter362 + inter384 + inter406*inter415*inter453*(inter477 + inter492 - 1.0L/2.0L*(xj - xk)*(-2*zk + 2*zl)) + inter408*inter415*inter419*inter453*inter464) + inter75*inter80*inter85*inter98*k_torsion*pn + inter9;
                hessian.at(3*indexes[1]+1,3*indexes[3]+0) += inter3 + inter75*inter78*k_torsion*pn*(inter106 + inter117 + inter129 + inter160 + inter278 + inter406*inter415*inter453*(inter493 + inter494 - 1.0L/2.0L*(-2*xk + 2*xl)*(yj - yk)) + inter408*inter415*inter433*inter442*inter453) + inter75*inter80*inter89*inter93*k_torsion*pn;
                hessian.at(3*indexes[1]+1,3*indexes[3]+1) += inter4 + inter75*inter78*k_torsion*pn*(inter139 + inter281 + inter295 + inter325 + inter344 + inter406*inter415*inter453*(-1.0L/2.0L*(-xj + xk)*(-2*xk + 2*xl) - 1.0L/2.0L*(zj - zk)*(2*zk - 2*zl)) + inter408*inter415*inter433*inter443*inter453) + inter75*inter80*inter83*inter89*k_torsion*pn;
                hessian.at(3*indexes[1]+1,3*indexes[3]+2) += inter25 + inter75*inter78*k_torsion*pn*(inter172 + inter239 + inter244 + inter314 + inter402 + inter406*inter415*inter453*(inter489 + inter498 - 1.0L/2.0L*(-yj + yk)*(2*zk - 2*zl)) + inter408*inter415*inter433*inter453*inter464) + inter75*inter80*inter89*inter98*k_torsion*pn;
                hessian.at(3*indexes[1]+2,3*indexes[3]+0) += inter44 + inter75*inter78*k_torsion*pn*(inter127 + inter149 + inter216 + inter327 + inter346 + inter406*inter415*inter453*(inter485 + inter486 - 1.0L/2.0L*(2*xk - 2*xl)*(-zj + zk)) + inter408*inter415*inter439*inter442*inter453) + inter75*inter80*inter81*inter93*k_torsion*pn;
                hessian.at(3*indexes[1]+2,3*indexes[3]+1) += inter47 + inter75*inter78*k_torsion*pn*(inter112 + inter121 + inter205 + inter248 + inter351 + inter406*inter415*inter453*(inter481 + inter487 - 1.0L/2.0L*(-2*yk + 2*yl)*(zj - zk)) + inter408*inter415*inter439*inter443*inter453) + inter75*inter80*inter81*inter83*k_torsion*pn;
                hessian.at(3*indexes[1]+2,3*indexes[3]+2) += inter32 + inter75*inter78*k_torsion*pn*(inter255 + inter256 + inter276 + inter374 + inter378 + inter406*inter415*inter453*(-1.0L/2.0L*(xj - xk)*(2*xk - 2*xl) - 1.0L/2.0L*(-yj + yk)*(-2*yk + 2*yl)) + inter408*inter415*inter439*inter453*inter464) + inter75*inter80*inter81*inter98*k_torsion*pn;
                hessian.at(3*indexes[2]+0,3*indexes[0]+0) += inter101*inter75*inter80*inter87*k_torsion*pn + inter7 + inter75*inter78*k_torsion*pn*(inter164 + inter175 + inter304 + inter332 + inter389 + inter407*inter411*inter420*inter453*inter459 + inter407*inter414*inter453*(-1.0L/2.0L*(2*yi - 2*yj)*(yj - yk) - 1.0L/2.0L*(-2*zi + 2*zj)*(-zj + zk)));
                hessian.at(3*indexes[2]+0,3*indexes[0]+1) += inter105*inter75*inter80*inter87*k_torsion*pn + inter51 + inter75*inter78*k_torsion*pn*(inter148 + inter192 + inter231 + inter369 + inter391 + inter407*inter411*inter427*inter453*inter459 + inter407*inter414*inter453*(inter495 + inter499 - 1.0L/2.0L*(-xj + xk)*(2*yi - 2*yj)));
                hessian.at(3*indexes[2]+0,3*indexes[0]+2) += inter38 + inter75*inter78*k_torsion*pn*(inter207 + inter208 + inter262 + inter298 + inter365 + inter407*inter411*inter446*inter453*inter459 + inter407*inter414*inter453*(inter480 + inter497 - 1.0L/2.0L*(xj - xk)*(-2*zi + 2*zj))) + inter75*inter80*inter87*inter88*k_torsion*pn;
                hessian.at(3*indexes[2]+1,3*indexes[0]+0) += inter101*inter75*inter80*inter86*k_torsion*pn + inter26 + inter75*inter78*k_torsion*pn*(inter132 + inter133 + inter293 + inter299 + inter324 + inter407*inter411*inter420*inter422*inter453 + inter407*inter414*inter453*(inter483 + inter500 - 1.0L/2.0L*(-2*xi + 2*xj)*(yj - yk)));
                hessian.at(3*indexes[2]+1,3*indexes[0]+1) += inter105*inter75*inter80*inter86*k_torsion*pn + inter58 + inter75*inter78*k_torsion*pn*(inter118 + inter217 + inter277 + inter366 + inter404 + inter407*inter411*inter422*inter427*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*xi + 2*xj)*(-xj + xk) - 1.0L/2.0L*(2*zi - 2*zj)*(zj - zk)));
                hessian.at(3*indexes[2]+1,3*indexes[0]+2) += inter49 + inter75*inter78*k_torsion*pn*(inter141 + inter188 + inter195 + inter309 + inter330 + inter407*inter411*inter422*inter446*inter453 + inter407*inter414*inter453*(inter482 + inter488 - 1.0L/2.0L*(-yj + yk)*(2*zi - 2*zj))) + inter75*inter80*inter86*inter88*k_torsion*pn;
                hessian.at(3*indexes[2]+2,3*indexes[0]+0) += inter101*inter75*inter80*inter84*k_torsion*pn + inter5 + inter75*inter78*k_torsion*pn*(inter136 + inter228 + inter251 + inter252 + inter377 + inter407*inter411*inter420*inter451*inter453 + inter407*inter414*inter453*(inter491 + inter496 - 1.0L/2.0L*(2*xi - 2*xj)*(-zj + zk)));
                hessian.at(3*indexes[2]+2,3*indexes[0]+1) += inter105*inter75*inter80*inter84*k_torsion*pn + inter55 + inter75*inter78*k_torsion*pn*(inter201 + inter215 + inter272 + inter329 + inter381 + inter407*inter411*inter427*inter451*inter453 + inter407*inter414*inter453*(inter479 + inter490 - 1.0L/2.0L*(-2*yi + 2*yj)*(zj - zk)));
                hessian.at(3*indexes[2]+2,3*indexes[0]+2) += inter53 + inter75*inter78*k_torsion*pn*(inter115 + inter196 + inter258 + inter305 + inter355 + inter407*inter411*inter446*inter451*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(2*xi - 2*xj)*(xj - xk) - 1.0L/2.0L*(-2*yi + 2*yj)*(-yj + yk))) + inter75*inter80*inter84*inter88*k_torsion*pn;
                hessian.at(3*indexes[2]+0,3*indexes[1]+0) += inter6 + inter75*inter78*k_torsion*pn*(inter154 + inter169 + inter189 + inter191 + inter230 + inter238 + inter310 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*yj + 2*yl)*(yk - yl) - 1.0L/2.0L*(2*zj - 2*zl)*(-zk + zl)) + inter407*inter411*inter453*inter457*inter459 + inter407*inter414*inter453*(-1.0L/2.0L*(-yi + yk)*(2*yi - 2*yj) - 1.0L/2.0L*(-2*zi + 2*zj)*(zi - zk)) + inter408*inter415*inter432*inter453*inter467) + inter75*inter80*inter87*inter96*k_torsion*pn;
                hessian.at(3*indexes[2]+0,3*indexes[1]+1) += inter103*inter75*inter80*inter87*k_torsion*pn + inter27 + inter75*inter78*k_torsion*pn*(inter125 + inter151 + inter177 + inter209 + inter236 + inter273 + inter352 + inter406*inter415*inter453*(inter478 + inter484 - 1.0L/2.0L*(-xk + xl)*(-2*yj + 2*yl)) + inter407*inter411*inter448*inter453*inter459 + inter407*inter414*inter453*(inter483 + inter500 - 1.0L/2.0L*(xi - xk)*(2*yi - 2*yj)) + inter408*inter415*inter432*inter440*inter453);
                hessian.at(3*indexes[2]+0,3*indexes[1]+2) += inter100*inter75*inter80*inter87*k_torsion*pn + inter50 + inter75*inter78*k_torsion*pn*(inter178 + inter182 + inter220 + inter232 + inter246 + inter260 + inter285 + inter406*inter415*inter453*(inter477 + inter492 - 1.0L/2.0L*(xk - xl)*(2*zj - 2*zl)) + inter407*inter411*inter438*inter453*inter459 + inter407*inter414*inter453*(inter491 + inter496 - 1.0L/2.0L*(-xi + xk)*(-2*zi + 2*zj)) + inter408*inter415*inter432*inter445*inter453);
                hessian.at(3*indexes[2]+1,3*indexes[1]+0) += inter2 + inter75*inter78*k_torsion*pn*(inter124 + inter261 + inter263 + inter300 + inter301 + inter323 + inter382 + inter406*inter415*inter453*(inter493 + inter494 - 1.0L/2.0L*(2*xj - 2*xl)*(yk - yl)) + inter407*inter411*inter422*inter453*inter457 + inter407*inter414*inter453*(inter495 + inter499 - 1.0L/2.0L*(-2*xi + 2*xj)*(-yi + yk)) + inter408*inter415*inter444*inter453*inter467) + inter75*inter80*inter86*inter96*k_torsion*pn;
                hessian.at(3*indexes[2]+1,3*indexes[1]+1) += inter103*inter75*inter80*inter86*k_torsion*pn + inter18 + inter75*inter78*k_torsion*pn*(inter157 + inter219 + inter259 + inter270 + inter316 + inter331 + inter363 + inter406*inter415*inter453*(-1.0L/2.0L*(2*xj - 2*xl)*(-xk + xl) - 1.0L/2.0L*(-2*zj + 2*zl)*(zk - zl)) + inter407*inter411*inter422*inter448*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*xi + 2*xj)*(xi - xk) - 1.0L/2.0L*(-zi + zk)*(2*zi - 2*zj)) + inter408*inter415*inter440*inter444*inter453);
                hessian.at(3*indexes[2]+1,3*indexes[1]+2) += inter100*inter75*inter80*inter86*k_torsion*pn + inter43 + inter75*inter78*k_torsion*pn*(inter158 + inter179 + inter268 + inter275 + inter280 + inter339 + inter364 + inter406*inter415*inter453*(inter489 + inter498 - 1.0L/2.0L*(-yk + yl)*(-2*zj + 2*zl)) + inter407*inter411*inter422*inter438*inter453 + inter407*inter414*inter453*(inter479 + inter490 - 1.0L/2.0L*(yi - yk)*(2*zi - 2*zj)) + inter408*inter415*inter444*inter445*inter453);
                hessian.at(3*indexes[2]+2,3*indexes[1]+0) += inter59 + inter75*inter78*k_torsion*pn*(inter135 + inter198 + inter282 + inter348 + inter361 + inter390 + inter395 + inter406*inter415*inter453*(inter485 + inter486 - 1.0L/2.0L*(-2*xj + 2*xl)*(-zk + zl)) + inter407*inter411*inter451*inter453*inter457 + inter407*inter414*inter453*(inter480 + inter497 - 1.0L/2.0L*(2*xi - 2*xj)*(zi - zk)) + inter408*inter415*inter453*inter466*inter467) + inter75*inter80*inter84*inter96*k_torsion*pn;
                hessian.at(3*indexes[2]+2,3*indexes[1]+1) += inter103*inter75*inter80*inter84*k_torsion*pn + inter24 + inter75*inter78*k_torsion*pn*(inter161 + inter168 + inter235 + inter250 + inter286 + inter345 + inter347 + inter406*inter415*inter453*(inter481 + inter487 - 1.0L/2.0L*(2*yj - 2*yl)*(zk - zl)) + inter407*inter411*inter448*inter451*inter453 + inter407*inter414*inter453*(inter482 + inter488 - 1.0L/2.0L*(-2*yi + 2*yj)*(-zi + zk)) + inter408*inter415*inter440*inter453*inter466);
                hessian.at(3*indexes[2]+2,3*indexes[1]+2) += inter100*inter75*inter80*inter84*k_torsion*pn + inter13 + inter75*inter78*k_torsion*pn*(inter142 + inter171 + inter173 + inter227 + inter290 + inter335 + inter401 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*xj + 2*xl)*(xk - xl) - 1.0L/2.0L*(2*yj - 2*yl)*(-yk + yl)) + inter407*inter411*inter438*inter451*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(-xi + xk)*(2*xi - 2*xj) - 1.0L/2.0L*(-2*yi + 2*yj)*(yi - yk)) + inter408*inter415*inter445*inter453*inter466);
                hessian.at(3*indexes[2]+0,3*indexes[2]+0) += inter75*inter78*k_torsion*pn*(2*inter406*inter414*inter432*inter453*inter459 + 2*inter406*inter415*inter432*inter458 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*yj + 2*yl)*(-yj + yl) - 1.0L/2.0L*(zj - zl)*(2*zj - 2*zl)) + inter407*inter411*inter447*inter453*inter459 + inter407*inter414*inter453*(-1.0L/2.0L*(yi - yj)*(2*yi - 2*yj) - 1.0L/2.0L*(-2*zi + 2*zj)*(-zi + zj)) + 2*inter407*inter414*inter458*inter459 + inter407*inter415*(2*(yi - yj)*(-yj + yl) + 2*(-zi + zj)*(zj - zl)) + inter408*inter415*inter432*inter453*inter463) + inter75*inter80*inter87*inter95*k_torsion*pn - inter76*inter79*pow(inter87, 2)*k_torsion*pow(pn, 2);
                hessian.at(3*indexes[2]+0,3*indexes[2]+1) += inter17 + inter75*inter78*k_torsion*pn*(inter108 + inter114 + inter116 + inter183 + inter185 + inter237 + inter393 - 1.0L/2.0L*inter406*inter415*inter453*(xj - xl)*(-2*yj + 2*yl) + inter407*inter411*inter449*inter453*inter459 - 1.0L/2.0L*inter407*inter414*inter453*(-xi + xj)*(2*yi - 2*yj) + inter408*inter415*inter432*inter453*inter456) + inter75*inter80*inter82*inter87*k_torsion*pn;
                hessian.at(3*indexes[2]+0,3*indexes[2]+2) += inter102*inter75*inter80*inter87*k_torsion*pn + inter54 + inter75*inter78*k_torsion*pn*(inter152 + inter203 + inter233 + inter257 + inter356 + inter380 + inter403 - 1.0L/2.0L*inter406*inter415*inter453*(-xj + xl)*(2*zj - 2*zl) + inter407*inter411*inter418*inter453*inter459 - 1.0L/2.0L*inter407*inter414*inter453*(xi - xj)*(-2*zi + 2*zj) + inter408*inter415*inter432*inter450*inter453);
                hessian.at(3*indexes[2]+1,3*indexes[2]+0) += inter17 + inter75*inter78*k_torsion*pn*(inter108 + inter114 + inter116 + inter183 + inter185 + inter237 + inter393 - 1.0L/2.0L*inter406*inter415*inter453*(2*xj - 2*xl)*(-yj + yl) + inter407*inter411*inter422*inter447*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(-2*xi + 2*xj)*(yi - yj) + inter408*inter415*inter444*inter453*inter463) + inter75*inter80*inter86*inter95*k_torsion*pn;
                hessian.at(3*indexes[2]+1,3*indexes[2]+1) += inter75*inter78*k_torsion*pn*(2*inter406*inter414*inter422*inter444*inter453 + 2*inter406*inter415*inter437*inter444 + inter406*inter415*inter453*(-1.0L/2.0L*(xj - xl)*(2*xj - 2*xl) - 1.0L/2.0L*(-2*zj + 2*zl)*(-zj + zl)) + inter407*inter411*inter422*inter449*inter453 + 2*inter407*inter414*inter422*inter437 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*xi + 2*xj)*(-xi + xj) - 1.0L/2.0L*(zi - zj)*(2*zi - 2*zj)) + inter407*inter415*(2*(-xi + xj)*(xj - xl) + 2*(zi - zj)*(-zj + zl)) + inter408*inter415*inter444*inter453*inter456) + inter75*inter80*inter82*inter86*k_torsion*pn - inter76*inter79*pow(inter86, 2)*k_torsion*pow(pn, 2);
                hessian.at(3*indexes[2]+1,3*indexes[2]+2) += inter102*inter75*inter80*inter86*k_torsion*pn + inter62 + inter75*inter78*k_torsion*pn*(inter119 + inter138 + inter145 + inter190 + inter242 + inter292 + inter354 - 1.0L/2.0L*inter406*inter415*inter453*(yj - yl)*(-2*zj + 2*zl) + inter407*inter411*inter418*inter422*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(-yi + yj)*(2*zi - 2*zj) + inter408*inter415*inter444*inter450*inter453);
                hessian.at(3*indexes[2]+2,3*indexes[2]+0) += inter54 + inter75*inter78*k_torsion*pn*(inter152 + inter203 + inter233 + inter257 + inter356 + inter380 + inter403 - 1.0L/2.0L*inter406*inter415*inter453*(-2*xj + 2*xl)*(zj - zl) + inter407*inter411*inter447*inter451*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(2*xi - 2*xj)*(-zi + zj) + inter408*inter415*inter453*inter463*inter466) + inter75*inter80*inter84*inter95*k_torsion*pn;
                hessian.at(3*indexes[2]+2,3*indexes[2]+1) += inter62 + inter75*inter78*k_torsion*pn*(inter119 + inter138 + inter145 + inter190 + inter242 + inter292 + inter354 - 1.0L/2.0L*inter406*inter415*inter453*(2*yj - 2*yl)*(-zj + zl) + inter407*inter411*inter449*inter451*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(-2*yi + 2*yj)*(zi - zj) + inter408*inter415*inter453*inter456*inter466) + inter75*inter80*inter82*inter84*k_torsion*pn;
                hessian.at(3*indexes[2]+2,3*indexes[2]+2) += inter102*inter75*inter80*inter84*k_torsion*pn + inter75*inter78*k_torsion*pn*(2*inter406*inter414*inter451*inter453*inter466 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*xj + 2*xl)*(-xj + xl) - 1.0L/2.0L*(yj - yl)*(2*yj - 2*yl)) + 2*inter406*inter415*inter462*inter466 + inter407*inter411*inter418*inter451*inter453 + 2*inter407*inter414*inter451*inter462 + inter407*inter414*inter453*(-1.0L/2.0L*(xi - xj)*(2*xi - 2*xj) - 1.0L/2.0L*(-2*yi + 2*yj)*(-yi + yj)) + inter407*inter415*(2*(xi - xj)*(-xj + xl) + 2*(-yi + yj)*(yj - yl)) + inter408*inter415*inter450*inter453*inter466) - inter76*inter79*pow(inter84, 2)*k_torsion*pow(pn, 2);
                hessian.at(3*indexes[2]+0,3*indexes[3]+0) += inter64 + inter75*inter78*k_torsion*pn*(inter123 + inter167 + inter303 + inter368 + inter394 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*yj + 2*yl)*(yj - yk) - 1.0L/2.0L*(-zj + zk)*(2*zj - 2*zl)) + inter408*inter415*inter432*inter442*inter453) + inter75*inter80*inter87*inter93*k_torsion*pn;
                hessian.at(3*indexes[2]+0,3*indexes[3]+1) += inter63 + inter75*inter78*k_torsion*pn*(inter111 + inter140 + inter269 + inter357 + inter396 + inter406*inter415*inter453*(inter493 + inter494 - 1.0L/2.0L*(-xj + xk)*(-2*yj + 2*yl)) + inter408*inter415*inter432*inter443*inter453) + inter75*inter80*inter83*inter87*k_torsion*pn;
                hessian.at(3*indexes[2]+0,3*indexes[3]+2) += inter69 + inter75*inter78*k_torsion*pn*(inter181 + inter211 + inter254 + inter328 + inter333 + inter406*inter415*inter453*(inter485 + inter486 - 1.0L/2.0L*(xj - xk)*(2*zj - 2*zl)) + inter408*inter415*inter432*inter453*inter464) + inter75*inter80*inter87*inter98*k_torsion*pn;
                hessian.at(3*indexes[2]+1,3*indexes[3]+0) += inter46 + inter75*inter78*k_torsion*pn*(inter176 + inter194 + inter200 + inter210 + inter294 + inter406*inter415*inter453*(inter478 + inter484 - 1.0L/2.0L*(2*xj - 2*xl)*(yj - yk)) + inter408*inter415*inter442*inter444*inter453) + inter75*inter80*inter86*inter93*k_torsion*pn;
                hessian.at(3*indexes[2]+1,3*indexes[3]+1) += inter0 + inter75*inter78*k_torsion*pn*(inter162 + inter197 + inter214 + inter317 + inter372 + inter406*inter415*inter453*(-1.0L/2.0L*(-xj + xk)*(2*xj - 2*xl) - 1.0L/2.0L*(-2*zj + 2*zl)*(zj - zk)) + inter408*inter415*inter443*inter444*inter453) + inter75*inter80*inter83*inter86*k_torsion*pn;
                hessian.at(3*indexes[2]+1,3*indexes[3]+2) += inter52 + inter75*inter78*k_torsion*pn*(inter153 + inter229 + inter267 + inter289 + inter398 + inter406*inter415*inter453*(inter481 + inter487 - 1.0L/2.0L*(-yj + yk)*(-2*zj + 2*zl)) + inter408*inter415*inter444*inter453*inter464) + inter75*inter80*inter86*inter98*k_torsion*pn;
                hessian.at(3*indexes[2]+2,3*indexes[3]+0) += inter42 + inter75*inter78*k_torsion*pn*(inter131 + inter264 + inter296 + inter302 + inter307 + inter406*inter415*inter453*(inter477 + inter492 - 1.0L/2.0L*(-2*xj + 2*xl)*(-zj + zk)) + inter408*inter415*inter442*inter453*inter466) + inter75*inter80*inter84*inter93*k_torsion*pn;
                hessian.at(3*indexes[2]+2,3*indexes[3]+1) += inter39 + inter75*inter78*k_torsion*pn*(inter159 + inter165 + inter311 + inter312 + inter386 + inter406*inter415*inter453*(inter489 + inter498 - 1.0L/2.0L*(2*yj - 2*yl)*(zj - zk)) + inter408*inter415*inter443*inter453*inter466) + inter75*inter80*inter83*inter84*k_torsion*pn;
                hessian.at(3*indexes[2]+2,3*indexes[3]+2) += inter72 + inter75*inter78*k_torsion*pn*(inter147 + inter226 + inter358 + inter360 + inter388 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*xj + 2*xl)*(xj - xk) - 1.0L/2.0L*(-yj + yk)*(2*yj - 2*yl)) + inter408*inter415*inter453*inter464*inter466) + inter75*inter80*inter84*inter98*k_torsion*pn;
                hessian.at(3*indexes[3]+0,3*indexes[0]+0) += inter101*inter75*inter80*inter99*k_torsion*pn + inter60 + inter67;
                hessian.at(3*indexes[3]+0,3*indexes[0]+1) += inter105*inter75*inter80*inter99*k_torsion*pn + inter29 + inter45;
                hessian.at(3*indexes[3]+0,3*indexes[0]+2) += inter14 + inter31 + inter75*inter80*inter88*inter99*k_torsion*pn;
                hessian.at(3*indexes[3]+1,3*indexes[0]+0) += inter101*inter75*inter80*inter97*k_torsion*pn + inter22 + inter65;
                hessian.at(3*indexes[3]+1,3*indexes[0]+1) += inter105*inter75*inter80*inter97*k_torsion*pn + inter48 + inter57;
                hessian.at(3*indexes[3]+1,3*indexes[0]+2) += inter21 + inter71 + inter75*inter80*inter88*inter97*k_torsion*pn;
                hessian.at(3*indexes[3]+2,3*indexes[0]+0) += inter10 + inter101*inter75*inter80*inter91*k_torsion*pn + inter16;
                hessian.at(3*indexes[3]+2,3*indexes[0]+1) += inter105*inter75*inter80*inter91*k_torsion*pn + inter23 + inter74;
                hessian.at(3*indexes[3]+2,3*indexes[0]+2) += inter12 + inter28 + inter75*inter80*inter88*inter91*k_torsion*pn;
                hessian.at(3*indexes[3]+0,3*indexes[1]+0) += inter73 + inter75*inter78*k_torsion*pn*(inter143 + inter156 + inter283 + inter291 + inter297 + inter406*inter415*inter453*(-1.0L/2.0L*(2*yj - 2*yk)*(yk - yl) - 1.0L/2.0L*(-2*zj + 2*zk)*(-zk + zl)) + inter408*inter415*inter435*inter453*inter467) + inter75*inter80*inter96*inter99*k_torsion*pn;
                hessian.at(3*indexes[3]+0,3*indexes[1]+1) += inter103*inter75*inter80*inter99*k_torsion*pn + inter3 + inter75*inter78*k_torsion*pn*(inter106 + inter117 + inter129 + inter160 + inter278 + inter406*inter415*inter453*(inter493 + inter494 - 1.0L/2.0L*(-xk + xl)*(2*yj - 2*yk)) + inter408*inter415*inter435*inter440*inter453);
                hessian.at(3*indexes[3]+0,3*indexes[1]+2) += inter100*inter75*inter80*inter99*k_torsion*pn + inter44 + inter75*inter78*k_torsion*pn*(inter127 + inter149 + inter216 + inter327 + inter346 + inter406*inter415*inter453*(inter485 + inter486 - 1.0L/2.0L*(xk - xl)*(-2*zj + 2*zk)) + inter408*inter415*inter435*inter445*inter453);
                hessian.at(3*indexes[3]+1,3*indexes[1]+0) += inter11 + inter75*inter78*k_torsion*pn*(inter266 + inter279 + inter383 + inter385 + inter397 + inter406*inter415*inter453*(inter478 + inter484 - 1.0L/2.0L*(-2*xj + 2*xk)*(yk - yl)) + inter408*inter415*inter425*inter453*inter467) + inter75*inter80*inter96*inter97*k_torsion*pn;
                hessian.at(3*indexes[3]+1,3*indexes[1]+1) += inter103*inter75*inter80*inter97*k_torsion*pn + inter4 + inter75*inter78*k_torsion*pn*(inter139 + inter281 + inter295 + inter325 + inter344 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*xj + 2*xk)*(-xk + xl) - 1.0L/2.0L*(2*zj - 2*zk)*(zk - zl)) + inter408*inter415*inter425*inter440*inter453);
                hessian.at(3*indexes[3]+1,3*indexes[1]+2) += inter100*inter75*inter80*inter97*k_torsion*pn + inter47 + inter75*inter78*k_torsion*pn*(inter112 + inter121 + inter205 + inter248 + inter351 + inter406*inter415*inter453*(inter481 + inter487 - 1.0L/2.0L*(-yk + yl)*(2*zj - 2*zk)) + inter408*inter415*inter425*inter445*inter453);
                hessian.at(3*indexes[3]+2,3*indexes[1]+0) += inter75*inter78*k_torsion*pn*(inter186 + inter223 + inter337 + inter362 + inter384 + inter406*inter415*inter453*(inter477 + inter492 - 1.0L/2.0L*(2*xj - 2*xk)*(-zk + zl)) + inter408*inter415*inter441*inter453*inter467) + inter75*inter80*inter91*inter96*k_torsion*pn + inter9;
                hessian.at(3*indexes[3]+2,3*indexes[1]+1) += inter103*inter75*inter80*inter91*k_torsion*pn + inter25 + inter75*inter78*k_torsion*pn*(inter172 + inter239 + inter244 + inter314 + inter402 + inter406*inter415*inter453*(inter489 + inter498 - 1.0L/2.0L*(-2*yj + 2*yk)*(zk - zl)) + inter408*inter415*inter440*inter441*inter453);
                hessian.at(3*indexes[3]+2,3*indexes[1]+2) += inter100*inter75*inter80*inter91*k_torsion*pn + inter32 + inter75*inter78*k_torsion*pn*(inter255 + inter256 + inter276 + inter374 + inter378 + inter406*inter415*inter453*(-1.0L/2.0L*(2*xj - 2*xk)*(xk - xl) - 1.0L/2.0L*(-2*yj + 2*yk)*(-yk + yl)) + inter408*inter415*inter441*inter445*inter453);
                hessian.at(3*indexes[3]+0,3*indexes[2]+0) += inter64 + inter75*inter78*k_torsion*pn*(inter123 + inter167 + inter303 + inter368 + inter394 + inter406*inter415*inter453*(-1.0L/2.0L*(-yj + yl)*(2*yj - 2*yk) - 1.0L/2.0L*(-2*zj + 2*zk)*(zj - zl)) + inter408*inter415*inter435*inter453*inter463) + inter75*inter80*inter95*inter99*k_torsion*pn;
                hessian.at(3*indexes[3]+0,3*indexes[2]+1) += inter46 + inter75*inter78*k_torsion*pn*(inter176 + inter194 + inter200 + inter210 + inter294 + inter406*inter415*inter453*(inter478 + inter484 - 1.0L/2.0L*(xj - xl)*(2*yj - 2*yk)) + inter408*inter415*inter435*inter453*inter456) + inter75*inter80*inter82*inter99*k_torsion*pn;
                hessian.at(3*indexes[3]+0,3*indexes[2]+2) += inter102*inter75*inter80*inter99*k_torsion*pn + inter42 + inter75*inter78*k_torsion*pn*(inter131 + inter264 + inter296 + inter302 + inter307 + inter406*inter415*inter453*(inter477 + inter492 - 1.0L/2.0L*(-xj + xl)*(-2*zj + 2*zk)) + inter408*inter415*inter435*inter450*inter453);
                hessian.at(3*indexes[3]+1,3*indexes[2]+0) += inter63 + inter75*inter78*k_torsion*pn*(inter111 + inter140 + inter269 + inter357 + inter396 + inter406*inter415*inter453*(inter493 + inter494 - 1.0L/2.0L*(-2*xj + 2*xk)*(-yj + yl)) + inter408*inter415*inter425*inter453*inter463) + inter75*inter80*inter95*inter97*k_torsion*pn;
                hessian.at(3*indexes[3]+1,3*indexes[2]+1) += inter0 + inter75*inter78*k_torsion*pn*(inter162 + inter197 + inter214 + inter317 + inter372 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*xj + 2*xk)*(xj - xl) - 1.0L/2.0L*(-zj + zl)*(2*zj - 2*zk)) + inter408*inter415*inter425*inter453*inter456) + inter75*inter80*inter82*inter97*k_torsion*pn;
                hessian.at(3*indexes[3]+1,3*indexes[2]+2) += inter102*inter75*inter80*inter97*k_torsion*pn + inter39 + inter75*inter78*k_torsion*pn*(inter159 + inter165 + inter311 + inter312 + inter386 + inter406*inter415*inter453*(inter489 + inter498 - 1.0L/2.0L*(yj - yl)*(2*zj - 2*zk)) + inter408*inter415*inter425*inter450*inter453);
                hessian.at(3*indexes[3]+2,3*indexes[2]+0) += inter69 + inter75*inter78*k_torsion*pn*(inter181 + inter211 + inter254 + inter328 + inter333 + inter406*inter415*inter453*(inter485 + inter486 - 1.0L/2.0L*(2*xj - 2*xk)*(zj - zl)) + inter408*inter415*inter441*inter453*inter463) + inter75*inter80*inter91*inter95*k_torsion*pn;
                hessian.at(3*indexes[3]+2,3*indexes[2]+1) += inter52 + inter75*inter78*k_torsion*pn*(inter153 + inter229 + inter267 + inter289 + inter398 + inter406*inter415*inter453*(inter481 + inter487 - 1.0L/2.0L*(-2*yj + 2*yk)*(-zj + zl)) + inter408*inter415*inter441*inter453*inter456) + inter75*inter80*inter82*inter91*k_torsion*pn;
                hessian.at(3*indexes[3]+2,3*indexes[2]+2) += inter102*inter75*inter80*inter91*k_torsion*pn + inter72 + inter75*inter78*k_torsion*pn*(inter147 + inter226 + inter358 + inter360 + inter388 + inter406*inter415*inter453*(-1.0L/2.0L*(-xj + xl)*(2*xj - 2*xk) - 1.0L/2.0L*(-2*yj + 2*yk)*(yj - yl)) + inter408*inter415*inter441*inter450*inter453);
                hessian.at(3*indexes[3]+0,3*indexes[3]+0) += inter75*inter78*k_torsion*pn*(2*inter406*inter415*inter431*inter435 + inter406*inter415*inter453*inter475 + inter408*inter415*inter435*inter442*inter453) + inter75*inter80*inter93*inter99*k_torsion*pn - inter76*inter79*pow(inter99, 2)*k_torsion*pow(pn, 2);
                hessian.at(3*indexes[3]+0,3*indexes[3]+1) += inter40 + inter75*inter78*k_torsion*pn*(inter146 + inter306 - 1.0L/2.0L*inter406*inter415*inter453*(-xj + xk)*(2*yj - 2*yk) + inter408*inter415*inter435*inter443*inter453) + inter75*inter80*inter83*inter99*k_torsion*pn;
                hessian.at(3*indexes[3]+0,3*indexes[3]+2) += inter1 + inter75*inter78*k_torsion*pn*(inter265 + inter321 - 1.0L/2.0L*inter406*inter415*inter453*(xj - xk)*(-2*zj + 2*zk) + inter408*inter415*inter435*inter453*inter464) + inter75*inter80*inter98*inter99*k_torsion*pn;
                hessian.at(3*indexes[3]+1,3*indexes[3]+0) += inter40 + inter75*inter78*k_torsion*pn*(inter146 + inter306 - 1.0L/2.0L*inter406*inter415*inter453*(-2*xj + 2*xk)*(yj - yk) + inter408*inter415*inter425*inter442*inter453) + inter75*inter80*inter93*inter97*k_torsion*pn;
                hessian.at(3*indexes[3]+1,3*indexes[3]+1) += inter75*inter78*k_torsion*pn*(2*inter406*inter415*inter425*inter430 + inter406*inter415*inter453*inter470 + inter408*inter415*inter425*inter443*inter453) + inter75*inter80*inter83*inter97*k_torsion*pn - inter76*inter79*pow(inter97, 2)*k_torsion*pow(pn, 2);
                hessian.at(3*indexes[3]+1,3*indexes[3]+2) += inter30 + inter75*inter78*k_torsion*pn*(inter253 + inter315 - 1.0L/2.0L*inter406*inter415*inter453*(-yj + yk)*(2*zj - 2*zk) + inter408*inter415*inter425*inter453*inter464) + inter75*inter80*inter97*inter98*k_torsion*pn;
                hessian.at(3*indexes[3]+2,3*indexes[3]+0) += inter1 + inter75*inter78*k_torsion*pn*(inter265 + inter321 - 1.0L/2.0L*inter406*inter415*inter453*(2*xj - 2*xk)*(-zj + zk) + inter408*inter415*inter441*inter442*inter453) + inter75*inter80*inter91*inter93*k_torsion*pn;
                hessian.at(3*indexes[3]+2,3*indexes[3]+1) += inter30 + inter75*inter78*k_torsion*pn*(inter253 + inter315 - 1.0L/2.0L*inter406*inter415*inter453*(-2*yj + 2*yk)*(zj - zk) + inter408*inter415*inter441*inter443*inter453) + inter75*inter80*inter83*inter91*k_torsion*pn;
                hessian.at(3*indexes[3]+2,3*indexes[3]+2) += inter75*inter78*k_torsion*pn*(2*inter406*inter415*inter421*inter441 + inter406*inter415*inter453*inter476 + inter408*inter415*inter441*inter453*inter464) + inter75*inter80*inter91*inter98*k_torsion*pn - inter76*inter79*pow(inter91, 2)*k_torsion*pow(pn, 2);
            }
            else{
                auto inter500 = -(-xj + xk)*(-yi + yj);
                auto inter499 = (-xj + xk)*(-yi + yj);
                auto inter498 = (-yj + yk)*(-zk + zl);
                auto inter497 = -(-xi + xj)*(-zj + zk);
                auto inter496 = -(-xj + xk)*(-zi + zj);
                auto inter495 = -(-xi + xj)*(-yj + yk);
                auto inter494 = (-xk + xl)*(-yj + yk);
                auto inter493 = -(-xj + xk)*(-yk + yl);
                auto inter492 = -(-xk + xl)*(-zj + zk);
                auto inter491 = (-xi + xj)*(-zj + zk);
                auto inter490 = -(-yj + yk)*(-zi + zj);
                auto inter489 = -(-yk + yl)*(-zj + zk);
                auto inter488 = -(-yi + yj)*(-zj + zk);
                auto inter487 = (-yk + yl)*(-zj + zk);
                auto inter486 = (-xk + xl)*(-zj + zk);
                auto inter485 = -(-xj + xk)*(-zk + zl);
                auto inter484 = -(-xk + xl)*(-yj + yk);
                auto inter483 = (-xi + xj)*(-yj + yk);
                auto inter482 = (-yj + yk)*(-zi + zj);
                auto inter481 = -(-yj + yk)*(-zk + zl);
                auto inter480 = (-xj + xk)*(-zi + zj);
                auto inter479 = (-yi + yj)*(-zj + zk);
                auto inter478 = (-xj + xk)*(-yk + yl);
                auto inter477 = (-xj + xk)*(-zk + zl);
                auto inter476 = -1.0L/2.0L*(xj - xk)*(2*xj - 2*xk) - 1.0L/2.0L*(-2*yj + 2*yk)*(-yj + yk);
                auto inter475 = -1.0L/2.0L*(yj - yk)*(2*yj - 2*yk) - 1.0L/2.0L*(-2*zj + 2*zk)*(-zj + zk);
                auto inter474 = inter479 + inter490;
                auto inter473 = inter483 + inter500;
                auto inter472 = inter489 + inter498;
                auto inter471 = inter478 + inter484;
                auto inter470 = -1.0L/2.0L*(-2*xj + 2*xk)*(-xj + xk) - 1.0L/2.0L*(zj - zk)*(2*zj - 2*zk);
                auto inter469 = inter485 + inter486;
                auto inter468 = inter480 + inter497;
                auto inter467 = -3.0L/2.0L*inter469*(-2*zk + 2*zl) - 3.0L/2.0L*inter471*(2*yk - 2*yl);
                auto inter466 = -1.0L/2.0L*inter469*(-2*xj + 2*xl) - 1.0L/2.0L*inter472*(2*yj - 2*yl);
                auto inter465 = inter468*(-zk + zl) + inter469*(zi - zk) + inter471*(-yi + yk) + inter473*(yk - yl);
                auto inter464 = -3.0L/2.0L*inter469*(2*xj - 2*xk) - 3.0L/2.0L*inter472*(-2*yj + 2*yk);
                auto inter463 = -3.0L/2.0L*inter469*(2*zj - 2*zl) - 3.0L/2.0L*inter471*(-2*yj + 2*yl);
                auto inter462 = inter468*(-xj + xl) + inter469*(xi - xj) + inter472*(-yi + yj) + inter474*(yj - yl);
                auto inter461 = -1.0L/2.0L*inter473*(2*xi - 2*xk) - 1.0L/2.0L*inter474*(-2*zi + 2*zk);
                auto inter460 = inter468*(xk - xl) + inter469*(-xi + xk) + inter472*(yi - yk) + inter474*(-yk + yl);
                auto inter459 = -1.0L/2.0L*inter468*(-2*zi + 2*zj) - 1.0L/2.0L*inter473*(2*yi - 2*yj);
                auto inter458 = inter468*(zj - zl) + inter469*(-zi + zj) + inter471*(yi - yj) + inter473*(-yj + yl);
                auto inter457 = -3.0L/2.0L*inter468*(2*zi - 2*zk) - 3.0L/2.0L*inter473*(-2*yi + 2*yk);
                auto inter456 = -3.0L/2.0L*inter471*(2*xj - 2*xl) - 3.0L/2.0L*inter472*(-2*zj + 2*zl);
                auto inter455 = -1.0L/2.0L*inter468*(2*xj - 2*xk) - 1.0L/2.0L*inter474*(-2*yj + 2*yk);
                auto inter454 = pow(inter469, 2) + pow(inter471, 2) + pow(inter472, 2);
                auto inter453 = inter468*inter469 + inter471*inter473 + inter472*inter474;
                auto inter452 = -1.0L/2.0L*inter468*(2*zi - 2*zk) - 1.0L/2.0L*inter473*(-2*yi + 2*yk);
                auto inter451 = -1.0L/2.0L*inter468*(2*xi - 2*xj) - 1.0L/2.0L*inter474*(-2*yi + 2*yj);
                auto inter450 = -3.0L/2.0L*inter469*(-2*xj + 2*xl) - 3.0L/2.0L*inter472*(2*yj - 2*yl);
                auto inter449 = -3.0L/2.0L*inter473*(-2*xi + 2*xj) - 3.0L/2.0L*inter474*(2*zi - 2*zj);
                auto inter448 = -3.0L/2.0L*inter473*(2*xi - 2*xk) - 3.0L/2.0L*inter474*(-2*zi + 2*zk);
                auto inter447 = -3.0L/2.0L*inter468*(-2*zi + 2*zj) - 3.0L/2.0L*inter473*(2*yi - 2*yj);
                auto inter446 = -3.0L/2.0L*inter468*(2*xj - 2*xk) - 3.0L/2.0L*inter474*(-2*yj + 2*yk);
                auto inter445 = -3.0L/2.0L*inter469*(2*xk - 2*xl) - 3.0L/2.0L*inter472*(-2*yk + 2*yl);
                auto inter444 = -1.0L/2.0L*inter471*(2*xj - 2*xl) - 1.0L/2.0L*inter472*(-2*zj + 2*zl);
                auto inter443 = -3.0L/2.0L*inter471*(-2*xj + 2*xk) - 3.0L/2.0L*inter472*(2*zj - 2*zk);
                auto inter442 = -3.0L/2.0L*inter469*(-2*zj + 2*zk) - 3.0L/2.0L*inter471*(2*yj - 2*yk);
                auto inter441 = -1.0L/2.0L*inter469*(2*xj - 2*xk) - 1.0L/2.0L*inter472*(-2*yj + 2*yk);
                auto inter440 = -3.0L/2.0L*inter471*(-2*xk + 2*xl) - 3.0L/2.0L*inter472*(2*zk - 2*zl);
                auto inter439 = -1.0L/2.0L*inter469*(2*xk - 2*xl) - 1.0L/2.0L*inter472*(-2*yk + 2*yl);
                auto inter438 = -3.0L/2.0L*inter468*(-2*xi + 2*xk) - 3.0L/2.0L*inter474*(2*yi - 2*yk);
                auto inter437 = inter471*(-xi + xj) + inter472*(zi - zj) + inter473*(xj - xl) + inter474*(-zj + zl);
                auto inter436 = inter471*(xi - xk) + inter472*(-zi + zk) + inter473*(-xk + xl) + inter474*(zk - zl);
                auto inter435 = -1.0L/2.0L*inter469*(-2*zj + 2*zk) - 1.0L/2.0L*inter471*(2*yj - 2*yk);
                auto inter434 = inter469*(-zj + zk) + inter471*(yj - yk);
                auto inter433 = -1.0L/2.0L*inter471*(-2*xk + 2*xl) - 1.0L/2.0L*inter472*(2*zk - 2*zl);
                auto inter432 = -1.0L/2.0L*inter469*(2*zj - 2*zl) - 1.0L/2.0L*inter471*(-2*yj + 2*yl);
                auto inter431 = inter468*(-zj + zk) + inter473*(yj - yk);
                auto inter430 = inter473*(-xj + xk) + inter474*(zj - zk);
                auto inter429 = -1.0L/2.0L*inter468*(-2*xi + 2*xk) - 1.0L/2.0L*inter474*(2*yi - 2*yk);
                auto inter428 = -1.0L/2.0L*inter473*(-2*xj + 2*xk) - 1.0L/2.0L*inter474*(2*zj - 2*zk);
                auto inter427 = -3.0L/2.0L*inter473*(-2*xj + 2*xk) - 3.0L/2.0L*inter474*(2*zj - 2*zk);
                auto inter426 = inter469*(xj - xk) + inter472*(-yj + yk);
                auto inter425 = -1.0L/2.0L*inter471*(-2*xj + 2*xk) - 1.0L/2.0L*inter472*(2*zj - 2*zk);
                auto inter424 = pow(inter468, 2) + pow(inter473, 2) + pow(inter474, 2);
                auto inter423 = inter471*(-xj + xk) + inter472*(zj - zk);
                auto inter422 = -1.0L/2.0L*inter473*(-2*xi + 2*xj) - 1.0L/2.0L*inter474*(2*zi - 2*zj);
                auto inter421 = inter468*(xj - xk) + inter474*(-yj + yk);
                auto inter420 = -3.0L/2.0L*inter468*(-2*zj + 2*zk) - 3.0L/2.0L*inter473*(2*yj - 2*yk);
                auto inter419 = -1.0L/2.0L*inter469*(-2*zk + 2*zl) - 1.0L/2.0L*inter471*(2*yk - 2*yl);
                auto inter418 = -3.0L/2.0L*inter468*(2*xi - 2*xj) - 3.0L/2.0L*inter474*(-2*yi + 2*yj);
                auto inter417 = -1.0L/2.0L*inter468*(-2*zj + 2*zk) - 1.0L/2.0L*inter473*(2*yj - 2*yk);
                auto inter416 = pow(inter424, -2);
                auto inter415 = pow(inter424, -1.0L/2.0L);
                auto inter414 = pow(inter424, -3.0L/2.0L);
                auto inter413 = 1.0/inter454;
                auto inter412 = pow(inter454, -2);
                auto inter411 = pow(inter424, -5.0L/2.0L);
                auto inter410 = 1.0/inter424;
                auto inter409 = pow(inter453, 2);
                auto inter408 = pow(inter454, -5.0L/2.0L);
                auto inter407 = pow(inter454, -1.0L/2.0L);
                auto inter406 = pow(inter454, -3.0L/2.0L);
                auto inter405 = inter407*inter414*inter434*inter455;
                auto inter404 = inter407*inter414*inter422*inter423;
                auto inter403 = inter406*inter414*inter432*inter451*inter453;
                auto inter402 = inter406*inter415*inter436*inter441;
                auto inter401 = inter407*inter414*inter451*inter460;
                auto inter400 = inter407*inter414*inter423*inter452;
                auto inter399 = inter407*inter415*(-xj + xk)*(yj - yk);
                auto inter398 = inter407*inter415*(inter479 + inter490 + (-yj + yk)*(zi - zj));
                auto inter397 = inter406*inter414*inter425*inter452*inter453;
                auto inter396 = inter407*inter414*inter430*inter459;
                auto inter395 = inter407*inter415*(inter477 + inter491 + inter492 + inter496 + (xi - xj)*(-zk + zl) + (-xj + xl)*(zi - zk));
                auto inter394 = inter406*inter414*inter435*inter453*inter459;
                auto inter393 = inter406*inter415*inter444*inter458;
                auto inter392 = inter407*inter414*inter423*inter461;
                auto inter391 = inter407*inter415*(inter478 + inter484 + (-xj + xk)*(-yj + yl));
                auto inter390 = inter406*inter415*inter419*inter462;
                auto inter389 = inter406*inter415*inter432*inter434;
                auto inter388 = inter407*inter415*((xi - xj)*(xj - xk) + (-yi + yj)*(-yj + yk));
                auto inter387 = inter406*inter415*inter423*inter439;
                auto inter386 = inter406*inter415*inter430*inter466;
                auto inter385 = inter407*inter414*inter430*inter452;
                auto inter384 = inter406*inter414*inter441*inter452*inter453;
                auto inter383 = inter406*inter415*inter419*inter430;
                auto inter382 = inter407*inter414*inter437*inter452;
                auto inter381 = inter407*inter415*(inter481 + inter487 + (yj - yl)*(zj - zk));
                auto inter380 = inter406*inter415*inter458*inter466;
                auto inter379 = inter407*inter414*inter426*inter452;
                auto inter378 = inter407*inter414*inter421*inter429;
                auto inter377 = inter407*inter415*(inter485 + inter486 + (-xj + xl)*(-zj + zk));
                auto inter376 = inter406*inter415*inter433*inter434;
                auto inter375 = inter407*inter414*inter417*inter423;
                auto inter374 = inter406*inter414*inter429*inter441*inter453;
                auto inter373 = inter407*inter414*inter426*inter461;
                auto inter372 = inter407*inter415*((-xi + xj)*(-xj + xk) + (zi - zj)*(zj - zk));
                auto inter371 = inter406*inter414*inter439*inter452*inter453;
                auto inter370 = inter407*inter415*((xj - xk)*(xk - xl) + (-yj + yk)*(-yk + yl));
                auto inter369 = inter406*inter414*inter428*inter432*inter453;
                auto inter368 = inter406*inter415*inter431*inter432;
                auto inter367 = inter406*inter414*inter419*inter453*inter455;
                auto inter366 = inter407*inter415*((-xj + xk)*(xj - xl) + (-zj + zl)*(zj - zk));
                auto inter365 = inter406*inter415*inter426*inter432;
                auto inter364 = inter407*inter414*inter422*inter460;
                auto inter363 = inter407*inter414*inter422*inter436;
                auto inter362 = inter407*inter414*inter421*inter452;
                auto inter361 = inter406*inter414*inter452*inter453*inter466;
                auto inter360 = inter407*inter414*inter421*inter451;
                auto inter359 = inter406*inter414*inter433*inter453*inter455;
                auto inter358 = inter406*inter415*inter441*inter462;
                auto inter357 = inter406*inter415*inter430*inter432;
                auto inter356 = inter406*inter415*inter432*inter462;
                auto inter355 = inter407*inter414*inter426*inter451;
                auto inter354 = inter406*inter414*inter422*inter453*inter466;
                auto inter353 = inter407*inter414*inter426*inter428;
                auto inter352 = inter407*inter415*(inter493 + inter494 + inter495 + inter499 + (xi - xk)*(-yj + yl) + (-xk + xl)*(yi - yj));
                auto inter351 = inter407*inter414*inter429*inter430;
                auto inter350 = inter406*inter415*inter419*inter423;
                auto inter349 = inter406*inter415*inter436*inter439;
                auto inter348 = inter407*inter414*inter452*inter462;
                auto inter347 = inter406*inter414*inter453*inter461*inter466;
                auto inter346 = inter406*inter415*inter435*inter460;
                auto inter345 = inter407*inter414*inter461*inter462;
                auto inter344 = inter406*inter415*inter425*inter436;
                auto inter343 = inter406*inter414*inter419*inter429*inter453;
                auto inter342 = inter407*inter414*inter426*inter429;
                auto inter341 = inter407*inter415*((-xj + xk)*(-xk + xl) + (zj - zk)*(zk - zl));
                auto inter340 = inter407*inter415*((yj - yk)*(yk - yl) + (-zj + zk)*(-zk + zl));
                auto inter339 = inter406*inter414*inter422*inter439*inter453;
                auto inter338 = inter406*inter414*inter428*inter433*inter453;
                auto inter337 = inter406*inter415*inter441*inter465;
                auto inter336 = inter407*inter414*inter455*inter465;
                auto inter335 = inter407*inter415*((-xi + xk)*(-xj + xl) + (xi - xj)*(xk - xl) + (-yi + yj)*(-yk + yl) + (yi - yk)*(yj - yl));
                auto inter334 = inter406*inter415*inter433*inter465;
                auto inter333 = inter407*inter414*inter421*inter459;
                auto inter332 = inter407*inter415*((-yj + yl)*(yj - yk) + (-zj + zk)*(zj - zl));
                auto inter331 = inter407*inter414*inter437*inter461;
                auto inter330 = inter407*inter415*(inter489 + inter498 + (-yj + yk)*(-zj + zl));
                auto inter329 = inter407*inter414*inter428*inter462;
                auto inter328 = inter406*inter415*inter421*inter432;
                auto inter327 = inter406*inter415*inter431*inter439;
                auto inter326 = inter407*inter414*inter417*inter436;
                auto inter325 = inter407*inter415*((xi - xk)*(-xj + xk) + (-zi + zk)*(zj - zk));
                auto inter324 = inter406*inter415*inter434*inter444;
                auto inter323 = inter406*inter415*inter419*inter437;
                auto inter322 = inter406*inter415*inter419*inter460;
                auto inter321 = inter406*inter415*inter421*inter435;
                auto inter320 = inter407*inter414*inter436*inter455;
                auto inter319 = inter407*inter415*(inter477 + inter492 + (xk - xl)*(-zj + zk));
                auto inter318 = inter406*inter414*inter419*inter453*inter461;
                auto inter317 = inter406*inter414*inter422*inter425*inter453;
                auto inter316 = inter406*inter415*inter436*inter444;
                auto inter315 = inter406*inter415*inter430*inter441;
                auto inter314 = inter406*inter414*inter441*inter453*inter461;
                auto inter313 = inter407*inter415*((xi - xk)*(yk - yl) + (-xk + xl)*(-yi + yk));
                auto inter312 = inter407*inter415*(inter482 + inter488 + (-yi + yj)*(zj - zk));
                auto inter311 = inter407*inter414*inter430*inter451;
                auto inter310 = inter406*inter414*inter432*inter452*inter453;
                auto inter309 = inter407*inter414*inter422*inter426;
                auto inter308 = inter407*inter414*inter423*inter429;
                auto inter307 = inter407*inter414*inter431*inter451;
                auto inter306 = inter406*inter415*inter425*inter431;
                auto inter305 = inter406*inter415*inter426*inter466;
                auto inter304 = inter407*inter414*inter434*inter459;
                auto inter303 = inter406*inter415*inter435*inter458;
                auto inter302 = inter407*inter415*(inter480 + inter497 + (xi - xj)*(-zj + zk));
                auto inter301 = inter407*inter414*inter422*inter465;
                auto inter300 = inter406*inter414*inter419*inter422*inter453;
                auto inter299 = inter407*inter414*inter417*inter437;
                auto inter298 = inter406*inter414*inter432*inter453*inter455;
                auto inter297 = inter407*inter415*((-yi + yk)*(yj - yk) + (zi - zk)*(-zj + zk));
                auto inter296 = inter406*inter415*inter435*inter462;
                auto inter295 = inter406*inter414*inter425*inter453*inter461;
                auto inter294 = inter406*inter415*inter431*inter444;
                auto inter293 = inter407*inter414*inter422*inter434;
                auto inter292 = inter407*inter414*inter437*inter451;
                auto inter291 = inter406*inter415*inter435*inter465;
                auto inter290 = inter406*inter414*inter429*inter453*inter466;
                auto inter289 = inter406*inter415*inter437*inter441;
                auto inter288 = inter406*inter414*inter439*inter453*inter455;
                auto inter287 = inter407*inter414*inter428*inter436;
                auto inter286 = inter407*inter415*(inter479 + inter489 + inter490 + inter498 + (-yi + yj)*(zk - zl) + (yj - yl)*(-zi + zk));
                auto inter285 = inter407*inter414*inter429*inter458;
                auto inter284 = inter407*inter414*inter429*inter436;
                auto inter283 = inter407*inter414*inter431*inter452;
                auto inter282 = inter406*inter415*inter465*inter466;
                auto inter281 = inter406*inter415*inter430*inter433;
                auto inter280 = inter407*inter415*(inter481 + inter482 + inter487 + inter488 + (yi - yk)*(-zj + zl) + (-yk + yl)*(zi - zj));
                auto inter279 = inter407*inter415*(inter495 + inter499 + (-xj + xk)*(-yi + yk));
                auto inter278 = inter406*inter415*inter435*inter436;
                auto inter277 = inter407*inter414*inter428*inter437;
                auto inter276 = inter407*inter415*((-xi + xk)*(xj - xk) + (yi - yk)*(-yj + yk));
                auto inter275 = inter406*inter415*inter437*inter439;
                auto inter274 = inter406*inter414*inter433*inter452*inter453;
                auto inter273 = inter406*inter414*inter433*inter453*inter459;
                auto inter272 = inter407*inter414*inter423*inter451;
                auto inter271 = inter407*inter414*inter434*inter461;
                auto inter270 = inter406*inter414*inter444*inter453*inter461;
                auto inter269 = inter406*inter415*inter425*inter458;
                auto inter268 = inter406*inter415*inter444*inter460;
                auto inter267 = inter406*inter415*inter421*inter444;
                auto inter266 = inter406*inter415*inter425*inter465;
                auto inter265 = inter406*inter415*inter431*inter441;
                auto inter264 = inter406*inter414*inter435*inter451*inter453;
                auto inter263 = inter407*inter415*(inter478 + inter483 + inter484 + inter500 + (-xi + xj)*(yk - yl) + (xj - xl)*(-yi + yk));
                auto inter262 = inter407*inter414*inter455*inter458;
                auto inter261 = inter406*inter414*inter444*inter452*inter453;
                auto inter260 = inter406*inter415*inter439*inter458;
                auto inter259 = inter407*inter415*((-xi + xj)*(-xk + xl) + (xi - xk)*(xj - xl) + (-zi + zk)*(-zj + zl) + (zi - zj)*(zk - zl));
                auto inter258 = inter407*inter415*((-xj + xl)*(xj - xk) + (-yj + yk)*(yj - yl));
                auto inter257 = inter406*inter414*inter453*inter459*inter466;
                auto inter256 = inter406*inter415*inter421*inter439;
                auto inter255 = inter406*inter415*inter441*inter460;
                auto inter254 = inter406*inter414*inter441*inter453*inter459;
                auto inter253 = inter406*inter415*inter421*inter425;
                auto inter252 = inter406*inter415*inter434*inter466;
                auto inter251 = inter407*inter414*inter417*inter462;
                auto inter250 = inter406*inter415*inter433*inter462;
                auto inter249 = inter407*inter415*(inter485 + inter486 + (xj - xk)*(-zk + zl));
                auto inter248 = inter406*inter415*inter430*inter439;
                auto inter247 = inter407*inter415*((-xi + xk)*(-zk + zl) + (xk - xl)*(zi - zk));
                auto inter246 = inter407*inter414*inter459*inter460;
                auto inter245 = inter407*inter415*((yi - yk)*(zk - zl) + (-yk + yl)*(-zi + zk));
                auto inter244 = inter407*inter414*inter421*inter461;
                auto inter243 = inter406*inter414*inter417*inter439*inter453;
                auto inter242 = inter406*inter415*inter444*inter462;
                auto inter241 = inter406*inter415*inter423*inter433;
                auto inter240 = inter406*inter415*inter426*inter439;
                auto inter239 = inter406*inter415*inter421*inter433;
                auto inter238 = inter407*inter414*inter459*inter465;
                auto inter237 = inter407*inter415*((-xi + xj)*(-yj + yl) + (xj - xl)*(yi - yj));
                auto inter236 = inter406*inter415*inter432*inter436;
                auto inter235 = inter406*inter415*inter436*inter466;
                auto inter234 = inter406*inter415*inter434*inter439;
                auto inter233 = inter407*inter414*inter459*inter462;
                auto inter232 = inter406*inter414*inter429*inter432*inter453;
                auto inter231 = inter407*inter414*inter423*inter459;
                auto inter230 = inter406*inter415*inter432*inter465;
                auto inter229 = inter407*inter414*inter421*inter422;
                auto inter228 = inter407*inter414*inter434*inter451;
                auto inter227 = inter406*inter414*inter439*inter451*inter453;
                auto inter226 = inter406*inter415*inter421*inter466;
                auto inter225 = inter407*inter414*inter429*inter434;
                auto inter224 = inter407*inter415*(xj - xk)*(-zj + zk);
                auto inter223 = inter406*inter415*inter419*inter421;
                auto inter222 = inter407*inter415*(inter478 + inter484 + (-xk + xl)*(yj - yk));
                auto inter221 = inter406*inter415*inter433*inter460;
                auto inter220 = inter406*inter414*inter439*inter453*inter459;
                auto inter219 = inter406*inter415*inter433*inter437;
                auto inter218 = inter407*inter414*inter428*inter434;
                auto inter217 = inter406*inter414*inter428*inter444*inter453;
                auto inter216 = inter407*inter415*(inter491 + inter496 + (-xi + xk)*(-zj + zk));
                auto inter215 = inter406*inter414*inter428*inter453*inter466;
                auto inter214 = inter406*inter415*inter425*inter437;
                auto inter213 = inter407*inter414*inter429*inter465;
                auto inter212 = inter406*inter415*inter439*inter465;
                auto inter211 = inter406*inter415*inter441*inter458;
                auto inter210 = inter407*inter415*(inter495 + inter499 + (-xi + xj)*(yj - yk));
                auto inter209 = inter407*inter414*inter458*inter461;
                auto inter208 = inter407*inter415*(inter477 + inter492 + (xj - xk)*(zj - zl));
                auto inter207 = inter407*inter414*inter426*inter459;
                auto inter206 = inter407*inter414*inter417*inter426;
                auto inter205 = inter406*inter414*inter425*inter429*inter453;
                auto inter204 = inter406*inter414*inter417*inter433*inter453;
                auto inter203 = inter407*inter415*((xi - xj)*(zj - zl) + (-xj + xl)*(-zi + zj));
                auto inter202 = inter407*inter414*inter428*inter465;
                auto inter201 = inter406*inter415*inter423*inter466;
                auto inter200 = inter406*inter414*inter422*inter435*inter453;
                auto inter199 = inter407*inter415*(-yj + yk)*(zj - zk);
                auto inter198 = inter407*inter414*inter451*inter465;
                auto inter197 = inter407*inter414*inter422*inter430;
                auto inter196 = inter407*inter414*inter455*inter462;
                auto inter195 = inter406*inter414*inter444*inter453*inter455;
                auto inter194 = inter406*inter415*inter435*inter437;
                auto inter193 = inter406*inter415*inter419*inter434;
                auto inter192 = inter406*inter415*inter423*inter432;
                auto inter191 = inter406*inter414*inter419*inter453*inter459;
                auto inter190 = inter406*inter415*inter437*inter466;
                auto inter189 = inter406*inter415*inter419*inter458;
                auto inter188 = inter406*inter415*inter426*inter444;
                auto inter187 = inter407*inter414*inter436*inter452;
                auto inter186 = inter407*inter415*(inter480 + inter497 + (xj - xk)*(zi - zk));
                auto inter185 = inter406*inter414*inter444*inter453*inter459;
                auto inter184 = inter407*inter414*inter461*inter465;
                auto inter183 = inter406*inter415*inter432*inter437;
                auto inter182 = inter406*inter415*inter432*inter460;
                auto inter181 = inter407*inter415*(inter491 + inter496 + (xj - xk)*(-zi + zj));
                auto inter180 = inter407*inter414*inter455*inter460;
                auto inter179 = inter407*inter414*inter429*inter437;
                auto inter178 = inter407*inter415*(inter480 + inter485 + inter486 + inter497 + (-xi + xk)*(zj - zl) + (xk - xl)*(-zi + zj));
                auto inter177 = inter407*inter414*inter436*inter459;
                auto inter176 = inter407*inter414*inter422*inter431;
                auto inter175 = inter407*inter414*inter417*inter458;
                auto inter174 = inter407*inter414*inter417*inter460;
                auto inter173 = inter406*inter415*inter439*inter462;
                auto inter172 = inter407*inter415*(inter482 + inter488 + (-yj + yk)*(-zi + zk));
                auto inter171 = inter406*inter415*inter460*inter466;
                auto inter170 = inter406*inter415*inter419*inter426;
                auto inter169 = inter407*inter414*inter452*inter458;
                auto inter168 = inter407*inter414*inter436*inter451;
                auto inter167 = inter407*inter415*((yi - yj)*(yj - yk) + (-zi + zj)*(-zj + zk));
                auto inter166 = inter406*inter414*inter439*inter453*inter461;
                auto inter165 = inter406*inter414*inter425*inter451*inter453;
                auto inter164 = inter406*inter414*inter417*inter432*inter453;
                auto inter163 = inter406*inter415*inter426*inter433;
                auto inter162 = inter406*inter415*inter430*inter444;
                auto inter161 = inter406*inter414*inter433*inter451*inter453;
                auto inter160 = inter406*inter415*inter431*inter433;
                auto inter159 = inter406*inter415*inter425*inter462;
                auto inter158 = inter406*inter414*inter429*inter444*inter453;
                auto inter157 = inter406*inter414*inter422*inter433*inter453;
                auto inter156 = inter406*inter414*inter435*inter452*inter453;
                auto inter155 = inter406*inter414*inter428*inter439*inter453;
                auto inter154 = inter407*inter415*((-yi + yk)*(-yj + yl) + (yi - yj)*(yk - yl) + (-zi + zj)*(-zk + zl) + (zi - zk)*(zj - zl));
                auto inter153 = inter406*inter414*inter422*inter441*inter453;
                auto inter152 = inter407*inter414*inter451*inter458;
                auto inter151 = inter406*inter414*inter432*inter453*inter461;
                auto inter150 = inter407*inter414*inter428*inter460;
                auto inter149 = inter406*inter414*inter429*inter435*inter453;
                auto inter148 = inter407*inter414*inter428*inter458;
                auto inter147 = inter406*inter414*inter441*inter451*inter453;
                auto inter146 = inter406*inter415*inter430*inter435;
                auto inter145 = inter407*inter415*((-yi + yj)*(-zj + zl) + (yj - yl)*(zi - zj));
                auto inter144 = inter407*inter415*(inter481 + inter487 + (-yj + yk)*(zk - zl));
                auto inter143 = inter406*inter415*inter419*inter431;
                auto inter142 = inter407*inter414*inter429*inter462;
                auto inter141 = inter407*inter414*inter437*inter455;
                auto inter140 = inter407*inter415*(inter483 + inter500 + (-xj + xk)*(yi - yj));
                auto inter139 = inter407*inter414*inter430*inter461;
                auto inter138 = inter406*inter414*inter444*inter451*inter453;
                auto inter137 = inter406*inter414*inter429*inter433*inter453;
                auto inter136 = inter406*inter414*inter417*inter453*inter466;
                auto inter135 = inter406*inter414*inter419*inter451*inter453;
                auto inter134 = inter407*inter415*(inter489 + inter498 + (-yk + yl)*(zj - zk));
                auto inter133 = inter407*inter415*(inter493 + inter494 + (xj - xl)*(yj - yk));
                auto inter132 = inter406*inter414*inter417*inter444*inter453;
                auto inter131 = inter406*inter415*inter431*inter466;
                auto inter130 = inter407*inter414*inter434*inter452;
                auto inter129 = inter407*inter414*inter431*inter461;
                auto inter128 = inter406*inter415*inter419*inter436;
                auto inter127 = inter407*inter414*inter429*inter431;
                auto inter126 = inter407*inter414*inter460*inter461;
                auto inter125 = inter406*inter415*inter433*inter458;
                auto inter124 = inter406*inter415*inter444*inter465;
                auto inter123 = inter407*inter414*inter431*inter459;
                auto inter122 = inter407*inter414*inter423*inter455;
                auto inter121 = inter407*inter415*(inter479 + inter490 + (yi - yk)*(zj - zk));
                auto inter120 = inter407*inter414*inter452*inter460;
                auto inter119 = inter407*inter414*inter422*inter462;
                auto inter118 = inter406*inter415*inter423*inter444;
                auto inter117 = inter406*inter414*inter435*inter453*inter461;
                auto inter116 = inter406*inter414*inter422*inter432*inter453;
                auto inter115 = inter406*inter414*inter453*inter455*inter466;
                auto inter114 = inter407*inter414*inter422*inter458;
                auto inter113 = inter407*inter414*inter417*inter465;
                auto inter112 = inter406*inter415*inter425*inter460;
                auto inter111 = inter406*inter414*inter425*inter453*inter459;
                auto inter110 = inter407*inter415*(inter493 + inter494 + (-xj + xk)*(yk - yl));
                auto inter109 = inter406*inter414*inter419*inter428*inter453;
                auto inter108 = inter407*inter414*inter437*inter459;
                auto inter107 = inter406*inter414*inter417*inter419*inter453;
                auto inter106 = inter407*inter415*(inter483 + inter500 + (xi - xk)*(yj - yk));
                auto inter105 = (1.0L/2.0L)*inter409*inter413*inter416*(-inter473*(-2*xj + 2*xk) - inter474*(2*zj - 2*zk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter471*(-xj + xk) + 2*inter472*(zj - zk));
                auto inter104 = inter407*inter414*inter453*inter455 + inter407*inter415*inter426;
                auto inter103 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter471*(-2*xk + 2*xl) - inter472*(2*zk - 2*zl)) + (1.0L/2.0L)*inter409*inter413*inter416*(-inter473*(2*xi - 2*xk) - inter474*(-2*zi + 2*zk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter471*(xi - xk) + 2*inter472*(-zi + zk) + 2*inter473*(-xk + xl) + 2*inter474*(zk - zl));
                auto inter102 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter469*(-2*xj + 2*xl) - inter472*(2*yj - 2*yl)) + (1.0L/2.0L)*inter409*inter413*inter416*(-inter468*(2*xi - 2*xj) - inter474*(-2*yi + 2*yj)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter468*(-xj + xl) + 2*inter469*(xi - xj) + 2*inter472*(-yi + yj) + 2*inter474*(yj - yl));
                auto inter101 = (1.0L/2.0L)*inter409*inter413*inter416*(-inter468*(-2*zj + 2*zk) - inter473*(2*yj - 2*yk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter469*(-zj + zk) + 2*inter471*(yj - yk));
                auto inter100 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter469*(2*xk - 2*xl) - inter472*(-2*yk + 2*yl)) + (1.0L/2.0L)*inter409*inter413*inter416*(-inter468*(-2*xi + 2*xk) - inter474*(2*yi - 2*yk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter468*(xk - xl) + 2*inter469*(-xi + xk) + 2*inter472*(yi - yk) + 2*inter474*(-yk + yl));
                auto inter99 = inter406*inter415*inter435*inter453 + inter407*inter415*inter431;
                auto inter98 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter469*(2*xj - 2*xk) - inter472*(-2*yj + 2*yk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter468*(xj - xk) + 2*inter474*(-yj + yk));
                auto inter97 = inter406*inter415*inter425*inter453 + inter407*inter415*inter430;
                auto inter96 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter469*(-2*zk + 2*zl) - inter471*(2*yk - 2*yl)) + (1.0L/2.0L)*inter409*inter413*inter416*(-inter468*(2*zi - 2*zk) - inter473*(-2*yi + 2*yk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter468*(-zk + zl) + 2*inter469*(zi - zk) + 2*inter471*(-yi + yk) + 2*inter473*(yk - yl));
                auto inter95 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter469*(2*zj - 2*zl) - inter471*(-2*yj + 2*yl)) + (1.0L/2.0L)*inter409*inter413*inter416*(-inter468*(-2*zi + 2*zj) - inter473*(2*yi - 2*yj)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter468*(zj - zl) + 2*inter469*(-zi + zj) + 2*inter471*(yi - yj) + 2*inter473*(-yj + yl));
                auto inter94 = inter407*inter414*inter428*inter453 + inter407*inter415*inter423;
                auto inter93 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter469*(-2*zj + 2*zk) - inter471*(2*yj - 2*yk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter468*(-zj + zk) + 2*inter473*(yj - yk));
                auto inter92 = inter407*inter414*inter417*inter453 + inter407*inter415*inter434;
                auto inter91 = inter406*inter415*inter441*inter453 + inter407*inter415*inter421;
                auto inter90 = -inter409*inter410*inter413 + 1;
                auto inter89 = inter406*inter415*inter433*inter453 + inter407*inter414*inter453*inter461 + inter407*inter415*inter436;
                auto inter88 = (1.0L/2.0L)*inter409*inter413*inter416*(-inter468*(2*xj - 2*xk) - inter474*(-2*yj + 2*yk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter469*(xj - xk) + 2*inter472*(-yj + yk));
                auto inter87 = inter406*inter415*inter432*inter453 + inter407*inter414*inter453*inter459 + inter407*inter415*inter458;
                auto inter86 = inter406*inter415*inter444*inter453 + inter407*inter414*inter422*inter453 + inter407*inter415*inter437;
                auto inter85 = inter406*inter415*inter419*inter453 + inter407*inter414*inter452*inter453 + inter407*inter415*inter465;
                auto inter84 = inter406*inter415*inter453*inter466 + inter407*inter414*inter451*inter453 + inter407*inter415*inter462;
                auto inter83 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter471*(-2*xj + 2*xk) - inter472*(2*zj - 2*zk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter473*(-xj + xk) + 2*inter474*(zj - zk));
                auto inter82 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter471*(2*xj - 2*xl) - inter472*(-2*zj + 2*zl)) + (1.0L/2.0L)*inter409*inter413*inter416*(-inter473*(-2*xi + 2*xj) - inter474*(2*zi - 2*zj)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter471*(-xi + xj) + 2*inter472*(zi - zj) + 2*inter473*(xj - xl) + 2*inter474*(-zj + zl));
                auto inter81 = inter406*inter415*inter439*inter453 + inter407*inter414*inter429*inter453 + inter407*inter415*inter460;
                auto inter80 = pow(inter90, -3.0L/2.0L);
                auto inter79 = 1.0/inter90;
                auto inter78 = pow(inter90, -1.0L/2.0L);
                auto inter77 = phi0 - pn*(CGAL_PI - acos(inter407*inter415*inter453));
                auto inter76 = cos(inter77);
                auto inter75 = sin(inter77);
                auto inter74 = inter75*inter78*k_torsion*pn*(inter199 + inter406*inter414*inter428*inter441*inter453 + inter406*inter415*inter423*inter441 + inter407*inter414*inter421*inter428);
                auto inter73 = -inter76*inter79*inter85*inter99*k_torsion*pow(pn, 2);
                auto inter72 = -inter76*inter79*inter84*inter91*k_torsion*pow(pn, 2);
                auto inter71 = inter75*inter78*k_torsion*pn*(inter199 + inter406*inter414*inter425*inter453*inter455 + inter406*inter415*inter425*inter426 + inter407*inter414*inter430*inter455);
                auto inter70 = -inter76*inter79*inter85*inter94*k_torsion*pow(pn, 2);
                auto inter69 = -inter76*inter79*inter87*inter91*k_torsion*pow(pn, 2);
                auto inter68 = -inter76*inter79*inter89*inter94*k_torsion*pow(pn, 2);
                auto inter67 = -inter76*inter79*inter92*inter99*k_torsion*pow(pn, 2);
                auto inter66 = -inter76*inter79*inter85*inter92*k_torsion*pow(pn, 2);
                auto inter65 = -inter76*inter79*inter92*inter97*k_torsion*pow(pn, 2);
                auto inter64 = -inter76*inter79*inter87*inter99*k_torsion*pow(pn, 2);
                auto inter63 = -inter76*inter79*inter87*inter97*k_torsion*pow(pn, 2);
                auto inter62 = -inter76*inter79*inter84*inter86*k_torsion*pow(pn, 2);
                auto inter61 = -inter76*inter79*inter85*inter89*k_torsion*pow(pn, 2);
                auto inter60 = inter75*inter78*k_torsion*pn*(inter406*inter414*inter417*inter435*inter453 + inter406*inter415*inter434*inter435 + inter407*inter414*inter417*inter431 + inter407*inter415*(pow(yj - yk, 2) + pow(-zj + zk, 2)));
                auto inter59 = -inter76*inter79*inter84*inter85*k_torsion*pow(pn, 2);
                auto inter58 = -inter76*inter79*inter86*inter94*k_torsion*pow(pn, 2);
                auto inter57 = inter75*inter78*k_torsion*pn*(inter406*inter414*inter425*inter428*inter453 + inter406*inter415*inter423*inter425 + inter407*inter414*inter428*inter430 + inter407*inter415*(pow(-xj + xk, 2) + pow(zj - zk, 2)));
                auto inter56 = -inter76*inter79*inter92*inter94*k_torsion*pow(pn, 2);
                auto inter55 = -inter76*inter79*inter84*inter94*k_torsion*pow(pn, 2);
                auto inter54 = -inter76*inter79*inter84*inter87*k_torsion*pow(pn, 2);
                auto inter53 = -inter104*inter76*inter79*inter84*k_torsion*pow(pn, 2);
                auto inter52 = -inter76*inter79*inter86*inter91*k_torsion*pow(pn, 2);
                auto inter51 = -inter76*inter79*inter87*inter94*k_torsion*pow(pn, 2);
                auto inter50 = -inter76*inter79*inter81*inter87*k_torsion*pow(pn, 2);
                auto inter49 = -inter104*inter76*inter79*inter86*k_torsion*pow(pn, 2);
                auto inter48 = -inter76*inter79*inter94*inter97*k_torsion*pow(pn, 2);
                auto inter47 = -inter76*inter79*inter81*inter97*k_torsion*pow(pn, 2);
                auto inter46 = -inter76*inter79*inter86*inter99*k_torsion*pow(pn, 2);
                auto inter45 = inter75*inter78*k_torsion*pn*(inter399 + inter406*inter414*inter428*inter435*inter453 + inter406*inter415*inter423*inter435 + inter407*inter414*inter428*inter431);
                auto inter44 = -inter76*inter79*inter81*inter99*k_torsion*pow(pn, 2);
                auto inter43 = -inter76*inter79*inter81*inter86*k_torsion*pow(pn, 2);
                auto inter42 = -inter76*inter79*inter84*inter99*k_torsion*pow(pn, 2);
                auto inter41 = -inter104*inter76*inter79*inter89*k_torsion*pow(pn, 2);
                auto inter40 = -inter76*inter79*inter97*inter99*k_torsion*pow(pn, 2);
                auto inter39 = -inter76*inter79*inter84*inter97*k_torsion*pow(pn, 2);
                auto inter38 = -inter104*inter76*inter79*inter87*k_torsion*pow(pn, 2);
                auto inter37 = -inter104*inter76*inter79*inter85*k_torsion*pow(pn, 2);
                auto inter36 = -inter104*inter76*inter79*inter92*k_torsion*pow(pn, 2);
                auto inter35 = -inter104*inter76*inter79*inter94*k_torsion*pow(pn, 2);
                auto inter34 = -inter76*inter79*inter81*inter92*k_torsion*pow(pn, 2);
                auto inter33 = -inter76*inter79*inter81*inter89*k_torsion*pow(pn, 2);
                auto inter32 = -inter76*inter79*inter81*inter91*k_torsion*pow(pn, 2);
                auto inter31 = -inter104*inter76*inter79*inter99*k_torsion*pow(pn, 2);
                auto inter30 = -inter76*inter79*inter91*inter97*k_torsion*pow(pn, 2);
                auto inter29 = -inter76*inter79*inter94*inter99*k_torsion*pow(pn, 2);
                auto inter28 = inter75*inter78*k_torsion*pn*(inter406*inter414*inter441*inter453*inter455 + inter406*inter415*inter426*inter441 + inter407*inter414*inter421*inter455 + inter407*inter415*(pow(xj - xk, 2) + pow(-yj + yk, 2)));
                auto inter27 = -inter76*inter79*inter87*inter89*k_torsion*pow(pn, 2);
                auto inter26 = -inter76*inter79*inter86*inter92*k_torsion*pow(pn, 2);
                auto inter25 = -inter76*inter79*inter89*inter91*k_torsion*pow(pn, 2);
                auto inter24 = -inter76*inter79*inter84*inter89*k_torsion*pow(pn, 2);
                auto inter23 = -inter76*inter79*inter91*inter94*k_torsion*pow(pn, 2);
                auto inter22 = inter75*inter78*k_torsion*pn*(inter399 + inter406*inter414*inter417*inter425*inter453 + inter406*inter415*inter425*inter434 + inter407*inter414*inter417*inter430);
                auto inter21 = -inter104*inter76*inter79*inter97*k_torsion*pow(pn, 2);
                auto inter20 = -inter76*inter79*inter81*inter94*k_torsion*pow(pn, 2);
                auto inter19 = -inter76*inter79*inter89*inter92*k_torsion*pow(pn, 2);
                auto inter18 = -inter76*inter79*inter86*inter89*k_torsion*pow(pn, 2);
                auto inter17 = -inter76*inter79*inter86*inter87*k_torsion*pow(pn, 2);
                auto inter16 = -inter76*inter79*inter91*inter92*k_torsion*pow(pn, 2);
                auto inter15 = -inter104*inter76*inter79*inter81*k_torsion*pow(pn, 2);
                auto inter14 = inter75*inter78*k_torsion*pn*(inter224 + inter406*inter414*inter435*inter453*inter455 + inter406*inter415*inter426*inter435 + inter407*inter414*inter431*inter455);
                auto inter13 = -inter76*inter79*inter81*inter84*k_torsion*pow(pn, 2);
                auto inter12 = -inter104*inter76*inter79*inter91*k_torsion*pow(pn, 2);
                auto inter11 = -inter76*inter79*inter85*inter97*k_torsion*pow(pn, 2);
                auto inter10 = inter75*inter78*k_torsion*pn*(inter224 + inter406*inter414*inter417*inter441*inter453 + inter406*inter415*inter434*inter441 + inter407*inter414*inter417*inter421);
                auto inter9 = -inter76*inter79*inter85*inter91*k_torsion*pow(pn, 2);
                auto inter8 = -inter76*inter79*inter81*inter85*k_torsion*pow(pn, 2);
                auto inter7 = -inter76*inter79*inter87*inter92*k_torsion*pow(pn, 2);
                auto inter6 = -inter76*inter79*inter85*inter87*k_torsion*pow(pn, 2);
                auto inter5 = -inter76*inter79*inter84*inter92*k_torsion*pow(pn, 2);
                auto inter4 = -inter76*inter79*inter89*inter97*k_torsion*pow(pn, 2);
                auto inter3 = -inter76*inter79*inter89*inter99*k_torsion*pow(pn, 2);
                auto inter2 = -inter76*inter79*inter85*inter86*k_torsion*pow(pn, 2);
                auto inter1 = -inter76*inter79*inter91*inter99*k_torsion*pow(pn, 2);
                auto inter0 = -inter76*inter79*inter86*inter97*k_torsion*pow(pn, 2);


                hessian.at(3*indexes[0]+0,3*indexes[0]+0) += inter101*inter75*inter80*inter92*k_torsion*pn + inter75*inter78*k_torsion*pn*(inter407*inter411*inter417*inter420*inter453 + 2*inter407*inter414*inter417*inter434 + inter407*inter414*inter453*inter475) - inter76*inter79*pow(inter92, 2)*k_torsion*pow(pn, 2);
                hessian.at(3*indexes[0]+0,3*indexes[0]+1) += inter105*inter75*inter80*inter92*k_torsion*pn + inter56 + inter75*inter78*k_torsion*pn*(inter218 + inter375 + inter407*inter411*inter417*inter427*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(-xj + xk)*(2*yj - 2*yk));
                hessian.at(3*indexes[0]+0,3*indexes[0]+2) += inter36 + inter75*inter78*k_torsion*pn*(inter206 + inter405 + inter407*inter411*inter417*inter446*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(xj - xk)*(-2*zj + 2*zk)) + inter75*inter80*inter88*inter92*k_torsion*pn;
                hessian.at(3*indexes[0]+1,3*indexes[0]+0) += inter101*inter75*inter80*inter94*k_torsion*pn + inter56 + inter75*inter78*k_torsion*pn*(inter218 + inter375 + inter407*inter411*inter420*inter428*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(-2*xj + 2*xk)*(yj - yk));
                hessian.at(3*indexes[0]+1,3*indexes[0]+1) += inter105*inter75*inter80*inter94*k_torsion*pn + inter75*inter78*k_torsion*pn*(inter407*inter411*inter427*inter428*inter453 + 2*inter407*inter414*inter423*inter428 + inter407*inter414*inter453*inter470) - inter76*inter79*pow(inter94, 2)*k_torsion*pow(pn, 2);
                hessian.at(3*indexes[0]+1,3*indexes[0]+2) += inter35 + inter75*inter78*k_torsion*pn*(inter122 + inter353 + inter407*inter411*inter428*inter446*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(-yj + yk)*(2*zj - 2*zk)) + inter75*inter80*inter88*inter94*k_torsion*pn;
                hessian.at(3*indexes[0]+2,3*indexes[0]+0) += inter101*inter104*inter75*inter80*k_torsion*pn + inter36 + inter75*inter78*k_torsion*pn*(inter206 + inter405 + inter407*inter411*inter420*inter453*inter455 - 1.0L/2.0L*inter407*inter414*inter453*(2*xj - 2*xk)*(-zj + zk));
                hessian.at(3*indexes[0]+2,3*indexes[0]+1) += inter104*inter105*inter75*inter80*k_torsion*pn + inter35 + inter75*inter78*k_torsion*pn*(inter122 + inter353 + inter407*inter411*inter427*inter453*inter455 - 1.0L/2.0L*inter407*inter414*inter453*(-2*yj + 2*yk)*(zj - zk));
                hessian.at(3*indexes[0]+2,3*indexes[0]+2) += -pow(inter104, 2)*inter76*inter79*k_torsion*pow(pn, 2) + inter104*inter75*inter80*inter88*k_torsion*pn + inter75*inter78*k_torsion*pn*(inter407*inter411*inter446*inter453*inter455 + 2*inter407*inter414*inter426*inter455 + inter407*inter414*inter453*inter476);
                hessian.at(3*indexes[0]+0,3*indexes[1]+0) += inter66 + inter75*inter78*k_torsion*pn*(inter107 + inter113 + inter130 + inter193 + inter340 + inter407*inter411*inter417*inter453*inter457 + inter407*inter414*inter453*(-1.0L/2.0L*(-yi + yk)*(2*yj - 2*yk) - 1.0L/2.0L*(zi - zk)*(-2*zj + 2*zk))) + inter75*inter80*inter92*inter96*k_torsion*pn;
                hessian.at(3*indexes[0]+0,3*indexes[1]+1) += inter103*inter75*inter80*inter92*k_torsion*pn + inter19 + inter75*inter78*k_torsion*pn*(inter204 + inter222 + inter271 + inter326 + inter376 + inter407*inter411*inter417*inter448*inter453 + inter407*inter414*inter453*(inter495 + inter499 - 1.0L/2.0L*(xi - xk)*(2*yj - 2*yk)));
                hessian.at(3*indexes[0]+0,3*indexes[1]+2) += inter100*inter75*inter80*inter92*k_torsion*pn + inter34 + inter75*inter78*k_torsion*pn*(inter174 + inter225 + inter234 + inter243 + inter319 + inter407*inter411*inter417*inter438*inter453 + inter407*inter414*inter453*(inter480 + inter497 - 1.0L/2.0L*(-xi + xk)*(-2*zj + 2*zk)));
                hessian.at(3*indexes[0]+1,3*indexes[1]+0) += inter70 + inter75*inter78*k_torsion*pn*(inter109 + inter110 + inter202 + inter350 + inter400 + inter407*inter411*inter428*inter453*inter457 + inter407*inter414*inter453*(inter483 + inter500 - 1.0L/2.0L*(-2*xj + 2*xk)*(-yi + yk))) + inter75*inter80*inter94*inter96*k_torsion*pn;
                hessian.at(3*indexes[0]+1,3*indexes[1]+1) += inter103*inter75*inter80*inter94*k_torsion*pn + inter68 + inter75*inter78*k_torsion*pn*(inter241 + inter287 + inter338 + inter341 + inter392 + inter407*inter411*inter428*inter448*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(xi - xk)*(-2*xj + 2*xk) - 1.0L/2.0L*(-zi + zk)*(2*zj - 2*zk)));
                hessian.at(3*indexes[0]+1,3*indexes[1]+2) += inter100*inter75*inter80*inter94*k_torsion*pn + inter20 + inter75*inter78*k_torsion*pn*(inter134 + inter150 + inter155 + inter308 + inter387 + inter407*inter411*inter428*inter438*inter453 + inter407*inter414*inter453*(inter482 + inter488 - 1.0L/2.0L*(yi - yk)*(2*zj - 2*zk)));
                hessian.at(3*indexes[0]+2,3*indexes[1]+0) += inter104*inter75*inter80*inter96*k_torsion*pn + inter37 + inter75*inter78*k_torsion*pn*(inter170 + inter249 + inter336 + inter367 + inter379 + inter407*inter411*inter453*inter455*inter457 + inter407*inter414*inter453*(inter491 + inter496 - 1.0L/2.0L*(2*xj - 2*xk)*(zi - zk)));
                hessian.at(3*indexes[0]+2,3*indexes[1]+1) += inter103*inter104*inter75*inter80*k_torsion*pn + inter41 + inter75*inter78*k_torsion*pn*(inter144 + inter163 + inter320 + inter359 + inter373 + inter407*inter411*inter448*inter453*inter455 + inter407*inter414*inter453*(inter479 + inter490 - 1.0L/2.0L*(-2*yj + 2*yk)*(-zi + zk)));
                hessian.at(3*indexes[0]+2,3*indexes[1]+2) += inter100*inter104*inter75*inter80*k_torsion*pn + inter15 + inter75*inter78*k_torsion*pn*(inter180 + inter240 + inter288 + inter342 + inter370 + inter407*inter411*inter438*inter453*inter455 + inter407*inter414*inter453*(-1.0L/2.0L*(-xi + xk)*(2*xj - 2*xk) - 1.0L/2.0L*(yi - yk)*(-2*yj + 2*yk)));
                hessian.at(3*indexes[0]+0,3*indexes[2]+0) += inter7 + inter75*inter78*k_torsion*pn*(inter164 + inter175 + inter304 + inter332 + inter389 + inter407*inter411*inter417*inter447*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(yi - yj)*(2*yj - 2*yk) - 1.0L/2.0L*(-zi + zj)*(-2*zj + 2*zk))) + inter75*inter80*inter92*inter95*k_torsion*pn;
                hessian.at(3*indexes[0]+0,3*indexes[2]+1) += inter26 + inter75*inter78*k_torsion*pn*(inter132 + inter133 + inter293 + inter299 + inter324 + inter407*inter411*inter417*inter449*inter453 + inter407*inter414*inter453*(inter483 + inter500 - 1.0L/2.0L*(-xi + xj)*(2*yj - 2*yk))) + inter75*inter80*inter82*inter92*k_torsion*pn;
                hessian.at(3*indexes[0]+0,3*indexes[2]+2) += inter102*inter75*inter80*inter92*k_torsion*pn + inter5 + inter75*inter78*k_torsion*pn*(inter136 + inter228 + inter251 + inter252 + inter377 + inter407*inter411*inter417*inter418*inter453 + inter407*inter414*inter453*(inter491 + inter496 - 1.0L/2.0L*(xi - xj)*(-2*zj + 2*zk)));
                hessian.at(3*indexes[0]+1,3*indexes[2]+0) += inter51 + inter75*inter78*k_torsion*pn*(inter148 + inter192 + inter231 + inter369 + inter391 + inter407*inter411*inter428*inter447*inter453 + inter407*inter414*inter453*(inter495 + inter499 - 1.0L/2.0L*(-2*xj + 2*xk)*(yi - yj))) + inter75*inter80*inter94*inter95*k_torsion*pn;
                hessian.at(3*indexes[0]+1,3*indexes[2]+1) += inter58 + inter75*inter78*k_torsion*pn*(inter118 + inter217 + inter277 + inter366 + inter404 + inter407*inter411*inter428*inter449*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(-xi + xj)*(-2*xj + 2*xk) - 1.0L/2.0L*(zi - zj)*(2*zj - 2*zk))) + inter75*inter80*inter82*inter94*k_torsion*pn;
                hessian.at(3*indexes[0]+1,3*indexes[2]+2) += inter102*inter75*inter80*inter94*k_torsion*pn + inter55 + inter75*inter78*k_torsion*pn*(inter201 + inter215 + inter272 + inter329 + inter381 + inter407*inter411*inter418*inter428*inter453 + inter407*inter414*inter453*(inter479 + inter490 - 1.0L/2.0L*(-yi + yj)*(2*zj - 2*zk)));
                hessian.at(3*indexes[0]+2,3*indexes[2]+0) += inter104*inter75*inter80*inter95*k_torsion*pn + inter38 + inter75*inter78*k_torsion*pn*(inter207 + inter208 + inter262 + inter298 + inter365 + inter407*inter411*inter447*inter453*inter455 + inter407*inter414*inter453*(inter480 + inter497 - 1.0L/2.0L*(2*xj - 2*xk)*(-zi + zj)));
                hessian.at(3*indexes[0]+2,3*indexes[2]+1) += inter104*inter75*inter80*inter82*k_torsion*pn + inter49 + inter75*inter78*k_torsion*pn*(inter141 + inter188 + inter195 + inter309 + inter330 + inter407*inter411*inter449*inter453*inter455 + inter407*inter414*inter453*(inter482 + inter488 - 1.0L/2.0L*(-2*yj + 2*yk)*(zi - zj)));
                hessian.at(3*indexes[0]+2,3*indexes[2]+2) += inter102*inter104*inter75*inter80*k_torsion*pn + inter53 + inter75*inter78*k_torsion*pn*(inter115 + inter196 + inter258 + inter305 + inter355 + inter407*inter411*inter418*inter453*inter455 + inter407*inter414*inter453*(-1.0L/2.0L*(xi - xj)*(2*xj - 2*xk) - 1.0L/2.0L*(-yi + yj)*(-2*yj + 2*yk)));
                hessian.at(3*indexes[0]+0,3*indexes[3]+0) += inter60 + inter67 + inter75*inter80*inter92*inter93*k_torsion*pn;
                hessian.at(3*indexes[0]+0,3*indexes[3]+1) += inter22 + inter65 + inter75*inter80*inter83*inter92*k_torsion*pn;
                hessian.at(3*indexes[0]+0,3*indexes[3]+2) += inter10 + inter16 + inter75*inter80*inter92*inter98*k_torsion*pn;
                hessian.at(3*indexes[0]+1,3*indexes[3]+0) += inter29 + inter45 + inter75*inter80*inter93*inter94*k_torsion*pn;
                hessian.at(3*indexes[0]+1,3*indexes[3]+1) += inter48 + inter57 + inter75*inter80*inter83*inter94*k_torsion*pn;
                hessian.at(3*indexes[0]+1,3*indexes[3]+2) += inter23 + inter74 + inter75*inter80*inter94*inter98*k_torsion*pn;
                hessian.at(3*indexes[0]+2,3*indexes[3]+0) += inter104*inter75*inter80*inter93*k_torsion*pn + inter14 + inter31;
                hessian.at(3*indexes[0]+2,3*indexes[3]+1) += inter104*inter75*inter80*inter83*k_torsion*pn + inter21 + inter71;
                hessian.at(3*indexes[0]+2,3*indexes[3]+2) += inter104*inter75*inter80*inter98*k_torsion*pn + inter12 + inter28;
                hessian.at(3*indexes[1]+0,3*indexes[0]+0) += inter101*inter75*inter80*inter85*k_torsion*pn + inter66 + inter75*inter78*k_torsion*pn*(inter107 + inter113 + inter130 + inter193 + inter340 + inter407*inter411*inter420*inter452*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*yi + 2*yk)*(yj - yk) - 1.0L/2.0L*(2*zi - 2*zk)*(-zj + zk)));
                hessian.at(3*indexes[1]+0,3*indexes[0]+1) += inter105*inter75*inter80*inter85*k_torsion*pn + inter70 + inter75*inter78*k_torsion*pn*(inter109 + inter110 + inter202 + inter350 + inter400 + inter407*inter411*inter427*inter452*inter453 + inter407*inter414*inter453*(inter483 + inter500 - 1.0L/2.0L*(-xj + xk)*(-2*yi + 2*yk)));
                hessian.at(3*indexes[1]+0,3*indexes[0]+2) += inter37 + inter75*inter78*k_torsion*pn*(inter170 + inter249 + inter336 + inter367 + inter379 + inter407*inter411*inter446*inter452*inter453 + inter407*inter414*inter453*(inter491 + inter496 - 1.0L/2.0L*(xj - xk)*(2*zi - 2*zk))) + inter75*inter80*inter85*inter88*k_torsion*pn;
                hessian.at(3*indexes[1]+1,3*indexes[0]+0) += inter101*inter75*inter80*inter89*k_torsion*pn + inter19 + inter75*inter78*k_torsion*pn*(inter204 + inter222 + inter271 + inter326 + inter376 + inter407*inter411*inter420*inter453*inter461 + inter407*inter414*inter453*(inter495 + inter499 - 1.0L/2.0L*(2*xi - 2*xk)*(yj - yk)));
                hessian.at(3*indexes[1]+1,3*indexes[0]+1) += inter105*inter75*inter80*inter89*k_torsion*pn + inter68 + inter75*inter78*k_torsion*pn*(inter241 + inter287 + inter338 + inter341 + inter392 + inter407*inter411*inter427*inter453*inter461 + inter407*inter414*inter453*(-1.0L/2.0L*(2*xi - 2*xk)*(-xj + xk) - 1.0L/2.0L*(-2*zi + 2*zk)*(zj - zk)));
                hessian.at(3*indexes[1]+1,3*indexes[0]+2) += inter41 + inter75*inter78*k_torsion*pn*(inter144 + inter163 + inter320 + inter359 + inter373 + inter407*inter411*inter446*inter453*inter461 + inter407*inter414*inter453*(inter479 + inter490 - 1.0L/2.0L*(-yj + yk)*(-2*zi + 2*zk))) + inter75*inter80*inter88*inter89*k_torsion*pn;
                hessian.at(3*indexes[1]+2,3*indexes[0]+0) += inter101*inter75*inter80*inter81*k_torsion*pn + inter34 + inter75*inter78*k_torsion*pn*(inter174 + inter225 + inter234 + inter243 + inter319 + inter407*inter411*inter420*inter429*inter453 + inter407*inter414*inter453*(inter480 + inter497 - 1.0L/2.0L*(-2*xi + 2*xk)*(-zj + zk)));
                hessian.at(3*indexes[1]+2,3*indexes[0]+1) += inter105*inter75*inter80*inter81*k_torsion*pn + inter20 + inter75*inter78*k_torsion*pn*(inter134 + inter150 + inter155 + inter308 + inter387 + inter407*inter411*inter427*inter429*inter453 + inter407*inter414*inter453*(inter482 + inter488 - 1.0L/2.0L*(2*yi - 2*yk)*(zj - zk)));
                hessian.at(3*indexes[1]+2,3*indexes[0]+2) += inter15 + inter75*inter78*k_torsion*pn*(inter180 + inter240 + inter288 + inter342 + inter370 + inter407*inter411*inter429*inter446*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*xi + 2*xk)*(xj - xk) - 1.0L/2.0L*(2*yi - 2*yk)*(-yj + yk))) + inter75*inter80*inter81*inter88*k_torsion*pn;
                hessian.at(3*indexes[1]+0,3*indexes[1]+0) += inter75*inter78*k_torsion*pn*(2*inter406*inter414*inter419*inter452*inter453 + 2*inter406*inter415*inter419*inter465 + inter406*inter415*inter453*(-1.0L/2.0L*(yk - yl)*(2*yk - 2*yl) - 1.0L/2.0L*(-2*zk + 2*zl)*(-zk + zl)) + inter407*inter411*inter452*inter453*inter457 + 2*inter407*inter414*inter452*inter465 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*yi + 2*yk)*(-yi + yk) - 1.0L/2.0L*(zi - zk)*(2*zi - 2*zk)) + inter407*inter415*(2*(-yi + yk)*(yk - yl) + 2*(zi - zk)*(-zk + zl)) + inter408*inter415*inter419*inter453*inter467) + inter75*inter80*inter85*inter96*k_torsion*pn - inter76*inter79*pow(inter85, 2)*k_torsion*pow(pn, 2);
                hessian.at(3*indexes[1]+0,3*indexes[1]+1) += inter103*inter75*inter80*inter85*k_torsion*pn + inter61 + inter75*inter78*k_torsion*pn*(inter128 + inter184 + inter187 + inter274 + inter313 + inter318 + inter334 - 1.0L/2.0L*inter406*inter415*inter453*(-xk + xl)*(2*yk - 2*yl) + inter407*inter411*inter448*inter452*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(xi - xk)*(-2*yi + 2*yk) + inter408*inter415*inter419*inter440*inter453);
                hessian.at(3*indexes[1]+0,3*indexes[1]+2) += inter100*inter75*inter80*inter85*k_torsion*pn + inter75*inter78*k_torsion*pn*(inter120 + inter212 + inter213 + inter247 + inter322 + inter343 + inter371 - 1.0L/2.0L*inter406*inter415*inter453*(xk - xl)*(-2*zk + 2*zl) + inter407*inter411*inter438*inter452*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(-xi + xk)*(2*zi - 2*zk) + inter408*inter415*inter419*inter445*inter453) + inter8;
                hessian.at(3*indexes[1]+1,3*indexes[1]+0) += inter61 + inter75*inter78*k_torsion*pn*(inter128 + inter184 + inter187 + inter274 + inter313 + inter318 + inter334 - 1.0L/2.0L*inter406*inter415*inter453*(-2*xk + 2*xl)*(yk - yl) + inter407*inter411*inter453*inter457*inter461 - 1.0L/2.0L*inter407*inter414*inter453*(2*xi - 2*xk)*(-yi + yk) + inter408*inter415*inter433*inter453*inter467) + inter75*inter80*inter89*inter96*k_torsion*pn;
                hessian.at(3*indexes[1]+1,3*indexes[1]+1) += inter103*inter75*inter80*inter89*k_torsion*pn + inter75*inter78*k_torsion*pn*(2*inter406*inter414*inter433*inter453*inter461 + 2*inter406*inter415*inter433*inter436 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*xk + 2*xl)*(-xk + xl) - 1.0L/2.0L*(zk - zl)*(2*zk - 2*zl)) + inter407*inter411*inter448*inter453*inter461 + 2*inter407*inter414*inter436*inter461 + inter407*inter414*inter453*(-1.0L/2.0L*(xi - xk)*(2*xi - 2*xk) - 1.0L/2.0L*(-2*zi + 2*zk)*(-zi + zk)) + inter407*inter415*(2*(xi - xk)*(-xk + xl) + 2*(-zi + zk)*(zk - zl)) + inter408*inter415*inter433*inter440*inter453) - inter76*inter79*pow(inter89, 2)*k_torsion*pow(pn, 2);
                hessian.at(3*indexes[1]+1,3*indexes[1]+2) += inter100*inter75*inter80*inter89*k_torsion*pn + inter33 + inter75*inter78*k_torsion*pn*(inter126 + inter137 + inter166 + inter221 + inter245 + inter284 + inter349 - 1.0L/2.0L*inter406*inter415*inter453*(-yk + yl)*(2*zk - 2*zl) + inter407*inter411*inter438*inter453*inter461 - 1.0L/2.0L*inter407*inter414*inter453*(yi - yk)*(-2*zi + 2*zk) + inter408*inter415*inter433*inter445*inter453);
                hessian.at(3*indexes[1]+2,3*indexes[1]+0) += inter75*inter78*k_torsion*pn*(inter120 + inter212 + inter213 + inter247 + inter322 + inter343 + inter371 - 1.0L/2.0L*inter406*inter415*inter453*(2*xk - 2*xl)*(-zk + zl) + inter407*inter411*inter429*inter453*inter457 - 1.0L/2.0L*inter407*inter414*inter453*(-2*xi + 2*xk)*(zi - zk) + inter408*inter415*inter439*inter453*inter467) + inter75*inter80*inter81*inter96*k_torsion*pn + inter8;
                hessian.at(3*indexes[1]+2,3*indexes[1]+1) += inter103*inter75*inter80*inter81*k_torsion*pn + inter33 + inter75*inter78*k_torsion*pn*(inter126 + inter137 + inter166 + inter221 + inter245 + inter284 + inter349 - 1.0L/2.0L*inter406*inter415*inter453*(-2*yk + 2*yl)*(zk - zl) + inter407*inter411*inter429*inter448*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(2*yi - 2*yk)*(-zi + zk) + inter408*inter415*inter439*inter440*inter453);
                hessian.at(3*indexes[1]+2,3*indexes[1]+2) += inter100*inter75*inter80*inter81*k_torsion*pn + inter75*inter78*k_torsion*pn*(2*inter406*inter414*inter429*inter439*inter453 + 2*inter406*inter415*inter439*inter460 + inter406*inter415*inter453*(-1.0L/2.0L*(xk - xl)*(2*xk - 2*xl) - 1.0L/2.0L*(-2*yk + 2*yl)*(-yk + yl)) + inter407*inter411*inter429*inter438*inter453 + 2*inter407*inter414*inter429*inter460 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*xi + 2*xk)*(-xi + xk) - 1.0L/2.0L*(yi - yk)*(2*yi - 2*yk)) + inter407*inter415*(2*(-xi + xk)*(xk - xl) + 2*(yi - yk)*(-yk + yl)) + inter408*inter415*inter439*inter445*inter453) - inter76*inter79*pow(inter81, 2)*k_torsion*pow(pn, 2);
                hessian.at(3*indexes[1]+0,3*indexes[2]+0) += inter6 + inter75*inter78*k_torsion*pn*(inter154 + inter169 + inter189 + inter191 + inter230 + inter238 + inter310 + inter406*inter415*inter453*(-1.0L/2.0L*(-yj + yl)*(2*yk - 2*yl) - 1.0L/2.0L*(zj - zl)*(-2*zk + 2*zl)) + inter407*inter411*inter447*inter452*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*yi + 2*yk)*(yi - yj) - 1.0L/2.0L*(-zi + zj)*(2*zi - 2*zk)) + inter408*inter415*inter419*inter453*inter463) + inter75*inter80*inter85*inter95*k_torsion*pn;
                hessian.at(3*indexes[1]+0,3*indexes[2]+1) += inter2 + inter75*inter78*k_torsion*pn*(inter124 + inter261 + inter263 + inter300 + inter301 + inter323 + inter382 + inter406*inter415*inter453*(inter493 + inter494 - 1.0L/2.0L*(xj - xl)*(2*yk - 2*yl)) + inter407*inter411*inter449*inter452*inter453 + inter407*inter414*inter453*(inter495 + inter499 - 1.0L/2.0L*(-xi + xj)*(-2*yi + 2*yk)) + inter408*inter415*inter419*inter453*inter456) + inter75*inter80*inter82*inter85*k_torsion*pn;
                hessian.at(3*indexes[1]+0,3*indexes[2]+2) += inter102*inter75*inter80*inter85*k_torsion*pn + inter59 + inter75*inter78*k_torsion*pn*(inter135 + inter198 + inter282 + inter348 + inter361 + inter390 + inter395 + inter406*inter415*inter453*(inter485 + inter486 - 1.0L/2.0L*(-xj + xl)*(-2*zk + 2*zl)) + inter407*inter411*inter418*inter452*inter453 + inter407*inter414*inter453*(inter480 + inter497 - 1.0L/2.0L*(xi - xj)*(2*zi - 2*zk)) + inter408*inter415*inter419*inter450*inter453);
                hessian.at(3*indexes[1]+1,3*indexes[2]+0) += inter27 + inter75*inter78*k_torsion*pn*(inter125 + inter151 + inter177 + inter209 + inter236 + inter273 + inter352 + inter406*inter415*inter453*(inter478 + inter484 - 1.0L/2.0L*(-2*xk + 2*xl)*(-yj + yl)) + inter407*inter411*inter447*inter453*inter461 + inter407*inter414*inter453*(inter483 + inter500 - 1.0L/2.0L*(2*xi - 2*xk)*(yi - yj)) + inter408*inter415*inter433*inter453*inter463) + inter75*inter80*inter89*inter95*k_torsion*pn;
                hessian.at(3*indexes[1]+1,3*indexes[2]+1) += inter18 + inter75*inter78*k_torsion*pn*(inter157 + inter219 + inter259 + inter270 + inter316 + inter331 + inter363 + inter406*inter415*inter453*(-1.0L/2.0L*(xj - xl)*(-2*xk + 2*xl) - 1.0L/2.0L*(-zj + zl)*(2*zk - 2*zl)) + inter407*inter411*inter449*inter453*inter461 + inter407*inter414*inter453*(-1.0L/2.0L*(-xi + xj)*(2*xi - 2*xk) - 1.0L/2.0L*(-2*zi + 2*zk)*(zi - zj)) + inter408*inter415*inter433*inter453*inter456) + inter75*inter80*inter82*inter89*k_torsion*pn;
                hessian.at(3*indexes[1]+1,3*indexes[2]+2) += inter102*inter75*inter80*inter89*k_torsion*pn + inter24 + inter75*inter78*k_torsion*pn*(inter161 + inter168 + inter235 + inter250 + inter286 + inter345 + inter347 + inter406*inter415*inter453*(inter481 + inter487 - 1.0L/2.0L*(yj - yl)*(2*zk - 2*zl)) + inter407*inter411*inter418*inter453*inter461 + inter407*inter414*inter453*(inter482 + inter488 - 1.0L/2.0L*(-yi + yj)*(-2*zi + 2*zk)) + inter408*inter415*inter433*inter450*inter453);
                hessian.at(3*indexes[1]+2,3*indexes[2]+0) += inter50 + inter75*inter78*k_torsion*pn*(inter178 + inter182 + inter220 + inter232 + inter246 + inter260 + inter285 + inter406*inter415*inter453*(inter477 + inter492 - 1.0L/2.0L*(2*xk - 2*xl)*(zj - zl)) + inter407*inter411*inter429*inter447*inter453 + inter407*inter414*inter453*(inter491 + inter496 - 1.0L/2.0L*(-2*xi + 2*xk)*(-zi + zj)) + inter408*inter415*inter439*inter453*inter463) + inter75*inter80*inter81*inter95*k_torsion*pn;
                hessian.at(3*indexes[1]+2,3*indexes[2]+1) += inter43 + inter75*inter78*k_torsion*pn*(inter158 + inter179 + inter268 + inter275 + inter280 + inter339 + inter364 + inter406*inter415*inter453*(inter489 + inter498 - 1.0L/2.0L*(-2*yk + 2*yl)*(-zj + zl)) + inter407*inter411*inter429*inter449*inter453 + inter407*inter414*inter453*(inter479 + inter490 - 1.0L/2.0L*(2*yi - 2*yk)*(zi - zj)) + inter408*inter415*inter439*inter453*inter456) + inter75*inter80*inter81*inter82*k_torsion*pn;
                hessian.at(3*indexes[1]+2,3*indexes[2]+2) += inter102*inter75*inter80*inter81*k_torsion*pn + inter13 + inter75*inter78*k_torsion*pn*(inter142 + inter171 + inter173 + inter227 + inter290 + inter335 + inter401 + inter406*inter415*inter453*(-1.0L/2.0L*(-xj + xl)*(2*xk - 2*xl) - 1.0L/2.0L*(yj - yl)*(-2*yk + 2*yl)) + inter407*inter411*inter418*inter429*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*xi + 2*xk)*(xi - xj) - 1.0L/2.0L*(-yi + yj)*(2*yi - 2*yk)) + inter408*inter415*inter439*inter450*inter453);
                hessian.at(3*indexes[1]+0,3*indexes[3]+0) += inter73 + inter75*inter78*k_torsion*pn*(inter143 + inter156 + inter283 + inter291 + inter297 + inter406*inter415*inter453*(-1.0L/2.0L*(yj - yk)*(2*yk - 2*yl) - 1.0L/2.0L*(-zj + zk)*(-2*zk + 2*zl)) + inter408*inter415*inter419*inter442*inter453) + inter75*inter80*inter85*inter93*k_torsion*pn;
                hessian.at(3*indexes[1]+0,3*indexes[3]+1) += inter11 + inter75*inter78*k_torsion*pn*(inter266 + inter279 + inter383 + inter385 + inter397 + inter406*inter415*inter453*(inter478 + inter484 - 1.0L/2.0L*(-xj + xk)*(2*yk - 2*yl)) + inter408*inter415*inter419*inter443*inter453) + inter75*inter80*inter83*inter85*k_torsion*pn;
                hessian.at(3*indexes[1]+0,3*indexes[3]+2) += inter75*inter78*k_torsion*pn*(inter186 + inter223 + inter337 + inter362 + inter384 + inter406*inter415*inter453*(inter477 + inter492 - 1.0L/2.0L*(xj - xk)*(-2*zk + 2*zl)) + inter408*inter415*inter419*inter453*inter464) + inter75*inter80*inter85*inter98*k_torsion*pn + inter9;
                hessian.at(3*indexes[1]+1,3*indexes[3]+0) += inter3 + inter75*inter78*k_torsion*pn*(inter106 + inter117 + inter129 + inter160 + inter278 + inter406*inter415*inter453*(inter493 + inter494 - 1.0L/2.0L*(-2*xk + 2*xl)*(yj - yk)) + inter408*inter415*inter433*inter442*inter453) + inter75*inter80*inter89*inter93*k_torsion*pn;
                hessian.at(3*indexes[1]+1,3*indexes[3]+1) += inter4 + inter75*inter78*k_torsion*pn*(inter139 + inter281 + inter295 + inter325 + inter344 + inter406*inter415*inter453*(-1.0L/2.0L*(-xj + xk)*(-2*xk + 2*xl) - 1.0L/2.0L*(zj - zk)*(2*zk - 2*zl)) + inter408*inter415*inter433*inter443*inter453) + inter75*inter80*inter83*inter89*k_torsion*pn;
                hessian.at(3*indexes[1]+1,3*indexes[3]+2) += inter25 + inter75*inter78*k_torsion*pn*(inter172 + inter239 + inter244 + inter314 + inter402 + inter406*inter415*inter453*(inter489 + inter498 - 1.0L/2.0L*(-yj + yk)*(2*zk - 2*zl)) + inter408*inter415*inter433*inter453*inter464) + inter75*inter80*inter89*inter98*k_torsion*pn;
                hessian.at(3*indexes[1]+2,3*indexes[3]+0) += inter44 + inter75*inter78*k_torsion*pn*(inter127 + inter149 + inter216 + inter327 + inter346 + inter406*inter415*inter453*(inter485 + inter486 - 1.0L/2.0L*(2*xk - 2*xl)*(-zj + zk)) + inter408*inter415*inter439*inter442*inter453) + inter75*inter80*inter81*inter93*k_torsion*pn;
                hessian.at(3*indexes[1]+2,3*indexes[3]+1) += inter47 + inter75*inter78*k_torsion*pn*(inter112 + inter121 + inter205 + inter248 + inter351 + inter406*inter415*inter453*(inter481 + inter487 - 1.0L/2.0L*(-2*yk + 2*yl)*(zj - zk)) + inter408*inter415*inter439*inter443*inter453) + inter75*inter80*inter81*inter83*k_torsion*pn;
                hessian.at(3*indexes[1]+2,3*indexes[3]+2) += inter32 + inter75*inter78*k_torsion*pn*(inter255 + inter256 + inter276 + inter374 + inter378 + inter406*inter415*inter453*(-1.0L/2.0L*(xj - xk)*(2*xk - 2*xl) - 1.0L/2.0L*(-yj + yk)*(-2*yk + 2*yl)) + inter408*inter415*inter439*inter453*inter464) + inter75*inter80*inter81*inter98*k_torsion*pn;
                hessian.at(3*indexes[2]+0,3*indexes[0]+0) += inter101*inter75*inter80*inter87*k_torsion*pn + inter7 + inter75*inter78*k_torsion*pn*(inter164 + inter175 + inter304 + inter332 + inter389 + inter407*inter411*inter420*inter453*inter459 + inter407*inter414*inter453*(-1.0L/2.0L*(2*yi - 2*yj)*(yj - yk) - 1.0L/2.0L*(-2*zi + 2*zj)*(-zj + zk)));
                hessian.at(3*indexes[2]+0,3*indexes[0]+1) += inter105*inter75*inter80*inter87*k_torsion*pn + inter51 + inter75*inter78*k_torsion*pn*(inter148 + inter192 + inter231 + inter369 + inter391 + inter407*inter411*inter427*inter453*inter459 + inter407*inter414*inter453*(inter495 + inter499 - 1.0L/2.0L*(-xj + xk)*(2*yi - 2*yj)));
                hessian.at(3*indexes[2]+0,3*indexes[0]+2) += inter38 + inter75*inter78*k_torsion*pn*(inter207 + inter208 + inter262 + inter298 + inter365 + inter407*inter411*inter446*inter453*inter459 + inter407*inter414*inter453*(inter480 + inter497 - 1.0L/2.0L*(xj - xk)*(-2*zi + 2*zj))) + inter75*inter80*inter87*inter88*k_torsion*pn;
                hessian.at(3*indexes[2]+1,3*indexes[0]+0) += inter101*inter75*inter80*inter86*k_torsion*pn + inter26 + inter75*inter78*k_torsion*pn*(inter132 + inter133 + inter293 + inter299 + inter324 + inter407*inter411*inter420*inter422*inter453 + inter407*inter414*inter453*(inter483 + inter500 - 1.0L/2.0L*(-2*xi + 2*xj)*(yj - yk)));
                hessian.at(3*indexes[2]+1,3*indexes[0]+1) += inter105*inter75*inter80*inter86*k_torsion*pn + inter58 + inter75*inter78*k_torsion*pn*(inter118 + inter217 + inter277 + inter366 + inter404 + inter407*inter411*inter422*inter427*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*xi + 2*xj)*(-xj + xk) - 1.0L/2.0L*(2*zi - 2*zj)*(zj - zk)));
                hessian.at(3*indexes[2]+1,3*indexes[0]+2) += inter49 + inter75*inter78*k_torsion*pn*(inter141 + inter188 + inter195 + inter309 + inter330 + inter407*inter411*inter422*inter446*inter453 + inter407*inter414*inter453*(inter482 + inter488 - 1.0L/2.0L*(-yj + yk)*(2*zi - 2*zj))) + inter75*inter80*inter86*inter88*k_torsion*pn;
                hessian.at(3*indexes[2]+2,3*indexes[0]+0) += inter101*inter75*inter80*inter84*k_torsion*pn + inter5 + inter75*inter78*k_torsion*pn*(inter136 + inter228 + inter251 + inter252 + inter377 + inter407*inter411*inter420*inter451*inter453 + inter407*inter414*inter453*(inter491 + inter496 - 1.0L/2.0L*(2*xi - 2*xj)*(-zj + zk)));
                hessian.at(3*indexes[2]+2,3*indexes[0]+1) += inter105*inter75*inter80*inter84*k_torsion*pn + inter55 + inter75*inter78*k_torsion*pn*(inter201 + inter215 + inter272 + inter329 + inter381 + inter407*inter411*inter427*inter451*inter453 + inter407*inter414*inter453*(inter479 + inter490 - 1.0L/2.0L*(-2*yi + 2*yj)*(zj - zk)));
                hessian.at(3*indexes[2]+2,3*indexes[0]+2) += inter53 + inter75*inter78*k_torsion*pn*(inter115 + inter196 + inter258 + inter305 + inter355 + inter407*inter411*inter446*inter451*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(2*xi - 2*xj)*(xj - xk) - 1.0L/2.0L*(-2*yi + 2*yj)*(-yj + yk))) + inter75*inter80*inter84*inter88*k_torsion*pn;
                hessian.at(3*indexes[2]+0,3*indexes[1]+0) += inter6 + inter75*inter78*k_torsion*pn*(inter154 + inter169 + inter189 + inter191 + inter230 + inter238 + inter310 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*yj + 2*yl)*(yk - yl) - 1.0L/2.0L*(2*zj - 2*zl)*(-zk + zl)) + inter407*inter411*inter453*inter457*inter459 + inter407*inter414*inter453*(-1.0L/2.0L*(-yi + yk)*(2*yi - 2*yj) - 1.0L/2.0L*(-2*zi + 2*zj)*(zi - zk)) + inter408*inter415*inter432*inter453*inter467) + inter75*inter80*inter87*inter96*k_torsion*pn;
                hessian.at(3*indexes[2]+0,3*indexes[1]+1) += inter103*inter75*inter80*inter87*k_torsion*pn + inter27 + inter75*inter78*k_torsion*pn*(inter125 + inter151 + inter177 + inter209 + inter236 + inter273 + inter352 + inter406*inter415*inter453*(inter478 + inter484 - 1.0L/2.0L*(-xk + xl)*(-2*yj + 2*yl)) + inter407*inter411*inter448*inter453*inter459 + inter407*inter414*inter453*(inter483 + inter500 - 1.0L/2.0L*(xi - xk)*(2*yi - 2*yj)) + inter408*inter415*inter432*inter440*inter453);
                hessian.at(3*indexes[2]+0,3*indexes[1]+2) += inter100*inter75*inter80*inter87*k_torsion*pn + inter50 + inter75*inter78*k_torsion*pn*(inter178 + inter182 + inter220 + inter232 + inter246 + inter260 + inter285 + inter406*inter415*inter453*(inter477 + inter492 - 1.0L/2.0L*(xk - xl)*(2*zj - 2*zl)) + inter407*inter411*inter438*inter453*inter459 + inter407*inter414*inter453*(inter491 + inter496 - 1.0L/2.0L*(-xi + xk)*(-2*zi + 2*zj)) + inter408*inter415*inter432*inter445*inter453);
                hessian.at(3*indexes[2]+1,3*indexes[1]+0) += inter2 + inter75*inter78*k_torsion*pn*(inter124 + inter261 + inter263 + inter300 + inter301 + inter323 + inter382 + inter406*inter415*inter453*(inter493 + inter494 - 1.0L/2.0L*(2*xj - 2*xl)*(yk - yl)) + inter407*inter411*inter422*inter453*inter457 + inter407*inter414*inter453*(inter495 + inter499 - 1.0L/2.0L*(-2*xi + 2*xj)*(-yi + yk)) + inter408*inter415*inter444*inter453*inter467) + inter75*inter80*inter86*inter96*k_torsion*pn;
                hessian.at(3*indexes[2]+1,3*indexes[1]+1) += inter103*inter75*inter80*inter86*k_torsion*pn + inter18 + inter75*inter78*k_torsion*pn*(inter157 + inter219 + inter259 + inter270 + inter316 + inter331 + inter363 + inter406*inter415*inter453*(-1.0L/2.0L*(2*xj - 2*xl)*(-xk + xl) - 1.0L/2.0L*(-2*zj + 2*zl)*(zk - zl)) + inter407*inter411*inter422*inter448*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*xi + 2*xj)*(xi - xk) - 1.0L/2.0L*(-zi + zk)*(2*zi - 2*zj)) + inter408*inter415*inter440*inter444*inter453);
                hessian.at(3*indexes[2]+1,3*indexes[1]+2) += inter100*inter75*inter80*inter86*k_torsion*pn + inter43 + inter75*inter78*k_torsion*pn*(inter158 + inter179 + inter268 + inter275 + inter280 + inter339 + inter364 + inter406*inter415*inter453*(inter489 + inter498 - 1.0L/2.0L*(-yk + yl)*(-2*zj + 2*zl)) + inter407*inter411*inter422*inter438*inter453 + inter407*inter414*inter453*(inter479 + inter490 - 1.0L/2.0L*(yi - yk)*(2*zi - 2*zj)) + inter408*inter415*inter444*inter445*inter453);
                hessian.at(3*indexes[2]+2,3*indexes[1]+0) += inter59 + inter75*inter78*k_torsion*pn*(inter135 + inter198 + inter282 + inter348 + inter361 + inter390 + inter395 + inter406*inter415*inter453*(inter485 + inter486 - 1.0L/2.0L*(-2*xj + 2*xl)*(-zk + zl)) + inter407*inter411*inter451*inter453*inter457 + inter407*inter414*inter453*(inter480 + inter497 - 1.0L/2.0L*(2*xi - 2*xj)*(zi - zk)) + inter408*inter415*inter453*inter466*inter467) + inter75*inter80*inter84*inter96*k_torsion*pn;
                hessian.at(3*indexes[2]+2,3*indexes[1]+1) += inter103*inter75*inter80*inter84*k_torsion*pn + inter24 + inter75*inter78*k_torsion*pn*(inter161 + inter168 + inter235 + inter250 + inter286 + inter345 + inter347 + inter406*inter415*inter453*(inter481 + inter487 - 1.0L/2.0L*(2*yj - 2*yl)*(zk - zl)) + inter407*inter411*inter448*inter451*inter453 + inter407*inter414*inter453*(inter482 + inter488 - 1.0L/2.0L*(-2*yi + 2*yj)*(-zi + zk)) + inter408*inter415*inter440*inter453*inter466);
                hessian.at(3*indexes[2]+2,3*indexes[1]+2) += inter100*inter75*inter80*inter84*k_torsion*pn + inter13 + inter75*inter78*k_torsion*pn*(inter142 + inter171 + inter173 + inter227 + inter290 + inter335 + inter401 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*xj + 2*xl)*(xk - xl) - 1.0L/2.0L*(2*yj - 2*yl)*(-yk + yl)) + inter407*inter411*inter438*inter451*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(-xi + xk)*(2*xi - 2*xj) - 1.0L/2.0L*(-2*yi + 2*yj)*(yi - yk)) + inter408*inter415*inter445*inter453*inter466);
                hessian.at(3*indexes[2]+0,3*indexes[2]+0) += inter75*inter78*k_torsion*pn*(2*inter406*inter414*inter432*inter453*inter459 + 2*inter406*inter415*inter432*inter458 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*yj + 2*yl)*(-yj + yl) - 1.0L/2.0L*(zj - zl)*(2*zj - 2*zl)) + inter407*inter411*inter447*inter453*inter459 + inter407*inter414*inter453*(-1.0L/2.0L*(yi - yj)*(2*yi - 2*yj) - 1.0L/2.0L*(-2*zi + 2*zj)*(-zi + zj)) + 2*inter407*inter414*inter458*inter459 + inter407*inter415*(2*(yi - yj)*(-yj + yl) + 2*(-zi + zj)*(zj - zl)) + inter408*inter415*inter432*inter453*inter463) + inter75*inter80*inter87*inter95*k_torsion*pn - inter76*inter79*pow(inter87, 2)*k_torsion*pow(pn, 2);
                hessian.at(3*indexes[2]+0,3*indexes[2]+1) += inter17 + inter75*inter78*k_torsion*pn*(inter108 + inter114 + inter116 + inter183 + inter185 + inter237 + inter393 - 1.0L/2.0L*inter406*inter415*inter453*(xj - xl)*(-2*yj + 2*yl) + inter407*inter411*inter449*inter453*inter459 - 1.0L/2.0L*inter407*inter414*inter453*(-xi + xj)*(2*yi - 2*yj) + inter408*inter415*inter432*inter453*inter456) + inter75*inter80*inter82*inter87*k_torsion*pn;
                hessian.at(3*indexes[2]+0,3*indexes[2]+2) += inter102*inter75*inter80*inter87*k_torsion*pn + inter54 + inter75*inter78*k_torsion*pn*(inter152 + inter203 + inter233 + inter257 + inter356 + inter380 + inter403 - 1.0L/2.0L*inter406*inter415*inter453*(-xj + xl)*(2*zj - 2*zl) + inter407*inter411*inter418*inter453*inter459 - 1.0L/2.0L*inter407*inter414*inter453*(xi - xj)*(-2*zi + 2*zj) + inter408*inter415*inter432*inter450*inter453);
                hessian.at(3*indexes[2]+1,3*indexes[2]+0) += inter17 + inter75*inter78*k_torsion*pn*(inter108 + inter114 + inter116 + inter183 + inter185 + inter237 + inter393 - 1.0L/2.0L*inter406*inter415*inter453*(2*xj - 2*xl)*(-yj + yl) + inter407*inter411*inter422*inter447*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(-2*xi + 2*xj)*(yi - yj) + inter408*inter415*inter444*inter453*inter463) + inter75*inter80*inter86*inter95*k_torsion*pn;
                hessian.at(3*indexes[2]+1,3*indexes[2]+1) += inter75*inter78*k_torsion*pn*(2*inter406*inter414*inter422*inter444*inter453 + 2*inter406*inter415*inter437*inter444 + inter406*inter415*inter453*(-1.0L/2.0L*(xj - xl)*(2*xj - 2*xl) - 1.0L/2.0L*(-2*zj + 2*zl)*(-zj + zl)) + inter407*inter411*inter422*inter449*inter453 + 2*inter407*inter414*inter422*inter437 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*xi + 2*xj)*(-xi + xj) - 1.0L/2.0L*(zi - zj)*(2*zi - 2*zj)) + inter407*inter415*(2*(-xi + xj)*(xj - xl) + 2*(zi - zj)*(-zj + zl)) + inter408*inter415*inter444*inter453*inter456) + inter75*inter80*inter82*inter86*k_torsion*pn - inter76*inter79*pow(inter86, 2)*k_torsion*pow(pn, 2);
                hessian.at(3*indexes[2]+1,3*indexes[2]+2) += inter102*inter75*inter80*inter86*k_torsion*pn + inter62 + inter75*inter78*k_torsion*pn*(inter119 + inter138 + inter145 + inter190 + inter242 + inter292 + inter354 - 1.0L/2.0L*inter406*inter415*inter453*(yj - yl)*(-2*zj + 2*zl) + inter407*inter411*inter418*inter422*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(-yi + yj)*(2*zi - 2*zj) + inter408*inter415*inter444*inter450*inter453);
                hessian.at(3*indexes[2]+2,3*indexes[2]+0) += inter54 + inter75*inter78*k_torsion*pn*(inter152 + inter203 + inter233 + inter257 + inter356 + inter380 + inter403 - 1.0L/2.0L*inter406*inter415*inter453*(-2*xj + 2*xl)*(zj - zl) + inter407*inter411*inter447*inter451*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(2*xi - 2*xj)*(-zi + zj) + inter408*inter415*inter453*inter463*inter466) + inter75*inter80*inter84*inter95*k_torsion*pn;
                hessian.at(3*indexes[2]+2,3*indexes[2]+1) += inter62 + inter75*inter78*k_torsion*pn*(inter119 + inter138 + inter145 + inter190 + inter242 + inter292 + inter354 - 1.0L/2.0L*inter406*inter415*inter453*(2*yj - 2*yl)*(-zj + zl) + inter407*inter411*inter449*inter451*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(-2*yi + 2*yj)*(zi - zj) + inter408*inter415*inter453*inter456*inter466) + inter75*inter80*inter82*inter84*k_torsion*pn;
                hessian.at(3*indexes[2]+2,3*indexes[2]+2) += inter102*inter75*inter80*inter84*k_torsion*pn + inter75*inter78*k_torsion*pn*(2*inter406*inter414*inter451*inter453*inter466 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*xj + 2*xl)*(-xj + xl) - 1.0L/2.0L*(yj - yl)*(2*yj - 2*yl)) + 2*inter406*inter415*inter462*inter466 + inter407*inter411*inter418*inter451*inter453 + 2*inter407*inter414*inter451*inter462 + inter407*inter414*inter453*(-1.0L/2.0L*(xi - xj)*(2*xi - 2*xj) - 1.0L/2.0L*(-2*yi + 2*yj)*(-yi + yj)) + inter407*inter415*(2*(xi - xj)*(-xj + xl) + 2*(-yi + yj)*(yj - yl)) + inter408*inter415*inter450*inter453*inter466) - inter76*inter79*pow(inter84, 2)*k_torsion*pow(pn, 2);
                hessian.at(3*indexes[2]+0,3*indexes[3]+0) += inter64 + inter75*inter78*k_torsion*pn*(inter123 + inter167 + inter303 + inter368 + inter394 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*yj + 2*yl)*(yj - yk) - 1.0L/2.0L*(-zj + zk)*(2*zj - 2*zl)) + inter408*inter415*inter432*inter442*inter453) + inter75*inter80*inter87*inter93*k_torsion*pn;
                hessian.at(3*indexes[2]+0,3*indexes[3]+1) += inter63 + inter75*inter78*k_torsion*pn*(inter111 + inter140 + inter269 + inter357 + inter396 + inter406*inter415*inter453*(inter493 + inter494 - 1.0L/2.0L*(-xj + xk)*(-2*yj + 2*yl)) + inter408*inter415*inter432*inter443*inter453) + inter75*inter80*inter83*inter87*k_torsion*pn;
                hessian.at(3*indexes[2]+0,3*indexes[3]+2) += inter69 + inter75*inter78*k_torsion*pn*(inter181 + inter211 + inter254 + inter328 + inter333 + inter406*inter415*inter453*(inter485 + inter486 - 1.0L/2.0L*(xj - xk)*(2*zj - 2*zl)) + inter408*inter415*inter432*inter453*inter464) + inter75*inter80*inter87*inter98*k_torsion*pn;
                hessian.at(3*indexes[2]+1,3*indexes[3]+0) += inter46 + inter75*inter78*k_torsion*pn*(inter176 + inter194 + inter200 + inter210 + inter294 + inter406*inter415*inter453*(inter478 + inter484 - 1.0L/2.0L*(2*xj - 2*xl)*(yj - yk)) + inter408*inter415*inter442*inter444*inter453) + inter75*inter80*inter86*inter93*k_torsion*pn;
                hessian.at(3*indexes[2]+1,3*indexes[3]+1) += inter0 + inter75*inter78*k_torsion*pn*(inter162 + inter197 + inter214 + inter317 + inter372 + inter406*inter415*inter453*(-1.0L/2.0L*(-xj + xk)*(2*xj - 2*xl) - 1.0L/2.0L*(-2*zj + 2*zl)*(zj - zk)) + inter408*inter415*inter443*inter444*inter453) + inter75*inter80*inter83*inter86*k_torsion*pn;
                hessian.at(3*indexes[2]+1,3*indexes[3]+2) += inter52 + inter75*inter78*k_torsion*pn*(inter153 + inter229 + inter267 + inter289 + inter398 + inter406*inter415*inter453*(inter481 + inter487 - 1.0L/2.0L*(-yj + yk)*(-2*zj + 2*zl)) + inter408*inter415*inter444*inter453*inter464) + inter75*inter80*inter86*inter98*k_torsion*pn;
                hessian.at(3*indexes[2]+2,3*indexes[3]+0) += inter42 + inter75*inter78*k_torsion*pn*(inter131 + inter264 + inter296 + inter302 + inter307 + inter406*inter415*inter453*(inter477 + inter492 - 1.0L/2.0L*(-2*xj + 2*xl)*(-zj + zk)) + inter408*inter415*inter442*inter453*inter466) + inter75*inter80*inter84*inter93*k_torsion*pn;
                hessian.at(3*indexes[2]+2,3*indexes[3]+1) += inter39 + inter75*inter78*k_torsion*pn*(inter159 + inter165 + inter311 + inter312 + inter386 + inter406*inter415*inter453*(inter489 + inter498 - 1.0L/2.0L*(2*yj - 2*yl)*(zj - zk)) + inter408*inter415*inter443*inter453*inter466) + inter75*inter80*inter83*inter84*k_torsion*pn;
                hessian.at(3*indexes[2]+2,3*indexes[3]+2) += inter72 + inter75*inter78*k_torsion*pn*(inter147 + inter226 + inter358 + inter360 + inter388 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*xj + 2*xl)*(xj - xk) - 1.0L/2.0L*(-yj + yk)*(2*yj - 2*yl)) + inter408*inter415*inter453*inter464*inter466) + inter75*inter80*inter84*inter98*k_torsion*pn;
                hessian.at(3*indexes[3]+0,3*indexes[0]+0) += inter101*inter75*inter80*inter99*k_torsion*pn + inter60 + inter67;
                hessian.at(3*indexes[3]+0,3*indexes[0]+1) += inter105*inter75*inter80*inter99*k_torsion*pn + inter29 + inter45;
                hessian.at(3*indexes[3]+0,3*indexes[0]+2) += inter14 + inter31 + inter75*inter80*inter88*inter99*k_torsion*pn;
                hessian.at(3*indexes[3]+1,3*indexes[0]+0) += inter101*inter75*inter80*inter97*k_torsion*pn + inter22 + inter65;
                hessian.at(3*indexes[3]+1,3*indexes[0]+1) += inter105*inter75*inter80*inter97*k_torsion*pn + inter48 + inter57;
                hessian.at(3*indexes[3]+1,3*indexes[0]+2) += inter21 + inter71 + inter75*inter80*inter88*inter97*k_torsion*pn;
                hessian.at(3*indexes[3]+2,3*indexes[0]+0) += inter10 + inter101*inter75*inter80*inter91*k_torsion*pn + inter16;
                hessian.at(3*indexes[3]+2,3*indexes[0]+1) += inter105*inter75*inter80*inter91*k_torsion*pn + inter23 + inter74;
                hessian.at(3*indexes[3]+2,3*indexes[0]+2) += inter12 + inter28 + inter75*inter80*inter88*inter91*k_torsion*pn;
                hessian.at(3*indexes[3]+0,3*indexes[1]+0) += inter73 + inter75*inter78*k_torsion*pn*(inter143 + inter156 + inter283 + inter291 + inter297 + inter406*inter415*inter453*(-1.0L/2.0L*(2*yj - 2*yk)*(yk - yl) - 1.0L/2.0L*(-2*zj + 2*zk)*(-zk + zl)) + inter408*inter415*inter435*inter453*inter467) + inter75*inter80*inter96*inter99*k_torsion*pn;
                hessian.at(3*indexes[3]+0,3*indexes[1]+1) += inter103*inter75*inter80*inter99*k_torsion*pn + inter3 + inter75*inter78*k_torsion*pn*(inter106 + inter117 + inter129 + inter160 + inter278 + inter406*inter415*inter453*(inter493 + inter494 - 1.0L/2.0L*(-xk + xl)*(2*yj - 2*yk)) + inter408*inter415*inter435*inter440*inter453);
                hessian.at(3*indexes[3]+0,3*indexes[1]+2) += inter100*inter75*inter80*inter99*k_torsion*pn + inter44 + inter75*inter78*k_torsion*pn*(inter127 + inter149 + inter216 + inter327 + inter346 + inter406*inter415*inter453*(inter485 + inter486 - 1.0L/2.0L*(xk - xl)*(-2*zj + 2*zk)) + inter408*inter415*inter435*inter445*inter453);
                hessian.at(3*indexes[3]+1,3*indexes[1]+0) += inter11 + inter75*inter78*k_torsion*pn*(inter266 + inter279 + inter383 + inter385 + inter397 + inter406*inter415*inter453*(inter478 + inter484 - 1.0L/2.0L*(-2*xj + 2*xk)*(yk - yl)) + inter408*inter415*inter425*inter453*inter467) + inter75*inter80*inter96*inter97*k_torsion*pn;
                hessian.at(3*indexes[3]+1,3*indexes[1]+1) += inter103*inter75*inter80*inter97*k_torsion*pn + inter4 + inter75*inter78*k_torsion*pn*(inter139 + inter281 + inter295 + inter325 + inter344 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*xj + 2*xk)*(-xk + xl) - 1.0L/2.0L*(2*zj - 2*zk)*(zk - zl)) + inter408*inter415*inter425*inter440*inter453);
                hessian.at(3*indexes[3]+1,3*indexes[1]+2) += inter100*inter75*inter80*inter97*k_torsion*pn + inter47 + inter75*inter78*k_torsion*pn*(inter112 + inter121 + inter205 + inter248 + inter351 + inter406*inter415*inter453*(inter481 + inter487 - 1.0L/2.0L*(-yk + yl)*(2*zj - 2*zk)) + inter408*inter415*inter425*inter445*inter453);
                hessian.at(3*indexes[3]+2,3*indexes[1]+0) += inter75*inter78*k_torsion*pn*(inter186 + inter223 + inter337 + inter362 + inter384 + inter406*inter415*inter453*(inter477 + inter492 - 1.0L/2.0L*(2*xj - 2*xk)*(-zk + zl)) + inter408*inter415*inter441*inter453*inter467) + inter75*inter80*inter91*inter96*k_torsion*pn + inter9;
                hessian.at(3*indexes[3]+2,3*indexes[1]+1) += inter103*inter75*inter80*inter91*k_torsion*pn + inter25 + inter75*inter78*k_torsion*pn*(inter172 + inter239 + inter244 + inter314 + inter402 + inter406*inter415*inter453*(inter489 + inter498 - 1.0L/2.0L*(-2*yj + 2*yk)*(zk - zl)) + inter408*inter415*inter440*inter441*inter453);
                hessian.at(3*indexes[3]+2,3*indexes[1]+2) += inter100*inter75*inter80*inter91*k_torsion*pn + inter32 + inter75*inter78*k_torsion*pn*(inter255 + inter256 + inter276 + inter374 + inter378 + inter406*inter415*inter453*(-1.0L/2.0L*(2*xj - 2*xk)*(xk - xl) - 1.0L/2.0L*(-2*yj + 2*yk)*(-yk + yl)) + inter408*inter415*inter441*inter445*inter453);
                hessian.at(3*indexes[3]+0,3*indexes[2]+0) += inter64 + inter75*inter78*k_torsion*pn*(inter123 + inter167 + inter303 + inter368 + inter394 + inter406*inter415*inter453*(-1.0L/2.0L*(-yj + yl)*(2*yj - 2*yk) - 1.0L/2.0L*(-2*zj + 2*zk)*(zj - zl)) + inter408*inter415*inter435*inter453*inter463) + inter75*inter80*inter95*inter99*k_torsion*pn;
                hessian.at(3*indexes[3]+0,3*indexes[2]+1) += inter46 + inter75*inter78*k_torsion*pn*(inter176 + inter194 + inter200 + inter210 + inter294 + inter406*inter415*inter453*(inter478 + inter484 - 1.0L/2.0L*(xj - xl)*(2*yj - 2*yk)) + inter408*inter415*inter435*inter453*inter456) + inter75*inter80*inter82*inter99*k_torsion*pn;
                hessian.at(3*indexes[3]+0,3*indexes[2]+2) += inter102*inter75*inter80*inter99*k_torsion*pn + inter42 + inter75*inter78*k_torsion*pn*(inter131 + inter264 + inter296 + inter302 + inter307 + inter406*inter415*inter453*(inter477 + inter492 - 1.0L/2.0L*(-xj + xl)*(-2*zj + 2*zk)) + inter408*inter415*inter435*inter450*inter453);
                hessian.at(3*indexes[3]+1,3*indexes[2]+0) += inter63 + inter75*inter78*k_torsion*pn*(inter111 + inter140 + inter269 + inter357 + inter396 + inter406*inter415*inter453*(inter493 + inter494 - 1.0L/2.0L*(-2*xj + 2*xk)*(-yj + yl)) + inter408*inter415*inter425*inter453*inter463) + inter75*inter80*inter95*inter97*k_torsion*pn;
                hessian.at(3*indexes[3]+1,3*indexes[2]+1) += inter0 + inter75*inter78*k_torsion*pn*(inter162 + inter197 + inter214 + inter317 + inter372 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*xj + 2*xk)*(xj - xl) - 1.0L/2.0L*(-zj + zl)*(2*zj - 2*zk)) + inter408*inter415*inter425*inter453*inter456) + inter75*inter80*inter82*inter97*k_torsion*pn;
                hessian.at(3*indexes[3]+1,3*indexes[2]+2) += inter102*inter75*inter80*inter97*k_torsion*pn + inter39 + inter75*inter78*k_torsion*pn*(inter159 + inter165 + inter311 + inter312 + inter386 + inter406*inter415*inter453*(inter489 + inter498 - 1.0L/2.0L*(yj - yl)*(2*zj - 2*zk)) + inter408*inter415*inter425*inter450*inter453);
                hessian.at(3*indexes[3]+2,3*indexes[2]+0) += inter69 + inter75*inter78*k_torsion*pn*(inter181 + inter211 + inter254 + inter328 + inter333 + inter406*inter415*inter453*(inter485 + inter486 - 1.0L/2.0L*(2*xj - 2*xk)*(zj - zl)) + inter408*inter415*inter441*inter453*inter463) + inter75*inter80*inter91*inter95*k_torsion*pn;
                hessian.at(3*indexes[3]+2,3*indexes[2]+1) += inter52 + inter75*inter78*k_torsion*pn*(inter153 + inter229 + inter267 + inter289 + inter398 + inter406*inter415*inter453*(inter481 + inter487 - 1.0L/2.0L*(-2*yj + 2*yk)*(-zj + zl)) + inter408*inter415*inter441*inter453*inter456) + inter75*inter80*inter82*inter91*k_torsion*pn;
                hessian.at(3*indexes[3]+2,3*indexes[2]+2) += inter102*inter75*inter80*inter91*k_torsion*pn + inter72 + inter75*inter78*k_torsion*pn*(inter147 + inter226 + inter358 + inter360 + inter388 + inter406*inter415*inter453*(-1.0L/2.0L*(-xj + xl)*(2*xj - 2*xk) - 1.0L/2.0L*(-2*yj + 2*yk)*(yj - yl)) + inter408*inter415*inter441*inter450*inter453);
                hessian.at(3*indexes[3]+0,3*indexes[3]+0) += inter75*inter78*k_torsion*pn*(2*inter406*inter415*inter431*inter435 + inter406*inter415*inter453*inter475 + inter408*inter415*inter435*inter442*inter453) + inter75*inter80*inter93*inter99*k_torsion*pn - inter76*inter79*pow(inter99, 2)*k_torsion*pow(pn, 2);
                hessian.at(3*indexes[3]+0,3*indexes[3]+1) += inter40 + inter75*inter78*k_torsion*pn*(inter146 + inter306 - 1.0L/2.0L*inter406*inter415*inter453*(-xj + xk)*(2*yj - 2*yk) + inter408*inter415*inter435*inter443*inter453) + inter75*inter80*inter83*inter99*k_torsion*pn;
                hessian.at(3*indexes[3]+0,3*indexes[3]+2) += inter1 + inter75*inter78*k_torsion*pn*(inter265 + inter321 - 1.0L/2.0L*inter406*inter415*inter453*(xj - xk)*(-2*zj + 2*zk) + inter408*inter415*inter435*inter453*inter464) + inter75*inter80*inter98*inter99*k_torsion*pn;
                hessian.at(3*indexes[3]+1,3*indexes[3]+0) += inter40 + inter75*inter78*k_torsion*pn*(inter146 + inter306 - 1.0L/2.0L*inter406*inter415*inter453*(-2*xj + 2*xk)*(yj - yk) + inter408*inter415*inter425*inter442*inter453) + inter75*inter80*inter93*inter97*k_torsion*pn;
                hessian.at(3*indexes[3]+1,3*indexes[3]+1) += inter75*inter78*k_torsion*pn*(2*inter406*inter415*inter425*inter430 + inter406*inter415*inter453*inter470 + inter408*inter415*inter425*inter443*inter453) + inter75*inter80*inter83*inter97*k_torsion*pn - inter76*inter79*pow(inter97, 2)*k_torsion*pow(pn, 2);
                hessian.at(3*indexes[3]+1,3*indexes[3]+2) += inter30 + inter75*inter78*k_torsion*pn*(inter253 + inter315 - 1.0L/2.0L*inter406*inter415*inter453*(-yj + yk)*(2*zj - 2*zk) + inter408*inter415*inter425*inter453*inter464) + inter75*inter80*inter97*inter98*k_torsion*pn;
                hessian.at(3*indexes[3]+2,3*indexes[3]+0) += inter1 + inter75*inter78*k_torsion*pn*(inter265 + inter321 - 1.0L/2.0L*inter406*inter415*inter453*(2*xj - 2*xk)*(-zj + zk) + inter408*inter415*inter441*inter442*inter453) + inter75*inter80*inter91*inter93*k_torsion*pn;
                hessian.at(3*indexes[3]+2,3*indexes[3]+1) += inter30 + inter75*inter78*k_torsion*pn*(inter253 + inter315 - 1.0L/2.0L*inter406*inter415*inter453*(-2*yj + 2*yk)*(zj - zk) + inter408*inter415*inter441*inter443*inter453) + inter75*inter80*inter83*inter91*k_torsion*pn;
                hessian.at(3*indexes[3]+2,3*indexes[3]+2) += inter75*inter78*k_torsion*pn*(2*inter406*inter415*inter421*inter441 + inter406*inter415*inter453*inter476 + inter408*inter415*inter441*inter453*inter464) + inter75*inter80*inter91*inter98*k_torsion*pn - inter76*inter79*pow(inter91, 2)*k_torsion*pow(pn, 2);
            }
        }
        else{

            auto inter500 = -(-xj + xk)*(-yi + yj);
            auto inter499 = (-xj + xk)*(-yi + yj);
            auto inter498 = (-yj + yk)*(-zk + zl);
            auto inter497 = -(-xi + xj)*(-zj + zk);
            auto inter496 = -(-xj + xk)*(-zi + zj);
            auto inter495 = -(-xi + xj)*(-yj + yk);
            auto inter494 = (-xk + xl)*(-yj + yk);
            auto inter493 = -(-xj + xk)*(-yk + yl);
            auto inter492 = -(-xk + xl)*(-zj + zk);
            auto inter491 = (-xi + xj)*(-zj + zk);
            auto inter490 = -(-yj + yk)*(-zi + zj);
            auto inter489 = -(-yk + yl)*(-zj + zk);
            auto inter488 = -(-yi + yj)*(-zj + zk);
            auto inter487 = (-yk + yl)*(-zj + zk);
            auto inter486 = (-xk + xl)*(-zj + zk);
            auto inter485 = -(-xj + xk)*(-zk + zl);
            auto inter484 = -(-xk + xl)*(-yj + yk);
            auto inter483 = (-xi + xj)*(-yj + yk);
            auto inter482 = (-yj + yk)*(-zi + zj);
            auto inter481 = -(-yj + yk)*(-zk + zl);
            auto inter480 = (-xj + xk)*(-zi + zj);
            auto inter479 = (-yi + yj)*(-zj + zk);
            auto inter478 = (-xj + xk)*(-yk + yl);
            auto inter477 = (-xj + xk)*(-zk + zl);
            auto inter476 = -1.0L/2.0L*(xj - xk)*(2*xj - 2*xk) - 1.0L/2.0L*(-2*yj + 2*yk)*(-yj + yk);
            auto inter475 = -1.0L/2.0L*(yj - yk)*(2*yj - 2*yk) - 1.0L/2.0L*(-2*zj + 2*zk)*(-zj + zk);
            auto inter474 = inter479 + inter490;
            auto inter473 = inter483 + inter500;
            auto inter472 = inter489 + inter498;
            auto inter471 = inter478 + inter484;
            auto inter470 = -1.0L/2.0L*(-2*xj + 2*xk)*(-xj + xk) - 1.0L/2.0L*(zj - zk)*(2*zj - 2*zk);
            auto inter469 = inter485 + inter486;
            auto inter468 = inter480 + inter497;
            auto inter467 = -3.0L/2.0L*inter469*(-2*zk + 2*zl) - 3.0L/2.0L*inter471*(2*yk - 2*yl);
            auto inter466 = -1.0L/2.0L*inter469*(-2*xj + 2*xl) - 1.0L/2.0L*inter472*(2*yj - 2*yl);
            auto inter465 = inter468*(-zk + zl) + inter469*(zi - zk) + inter471*(-yi + yk) + inter473*(yk - yl);
            auto inter464 = -3.0L/2.0L*inter469*(2*xj - 2*xk) - 3.0L/2.0L*inter472*(-2*yj + 2*yk);
            auto inter463 = -3.0L/2.0L*inter469*(2*zj - 2*zl) - 3.0L/2.0L*inter471*(-2*yj + 2*yl);
            auto inter462 = inter468*(-xj + xl) + inter469*(xi - xj) + inter472*(-yi + yj) + inter474*(yj - yl);
            auto inter461 = -1.0L/2.0L*inter473*(2*xi - 2*xk) - 1.0L/2.0L*inter474*(-2*zi + 2*zk);
            auto inter460 = inter468*(xk - xl) + inter469*(-xi + xk) + inter472*(yi - yk) + inter474*(-yk + yl);
            auto inter459 = -1.0L/2.0L*inter468*(-2*zi + 2*zj) - 1.0L/2.0L*inter473*(2*yi - 2*yj);
            auto inter458 = inter468*(zj - zl) + inter469*(-zi + zj) + inter471*(yi - yj) + inter473*(-yj + yl);
            auto inter457 = -3.0L/2.0L*inter468*(2*zi - 2*zk) - 3.0L/2.0L*inter473*(-2*yi + 2*yk);
            auto inter456 = -3.0L/2.0L*inter471*(2*xj - 2*xl) - 3.0L/2.0L*inter472*(-2*zj + 2*zl);
            auto inter455 = -1.0L/2.0L*inter468*(2*xj - 2*xk) - 1.0L/2.0L*inter474*(-2*yj + 2*yk);
            auto inter454 = pow(inter469, 2) + pow(inter471, 2) + pow(inter472, 2);
            auto inter453 = inter468*inter469 + inter471*inter473 + inter472*inter474;
            auto inter452 = -1.0L/2.0L*inter468*(2*zi - 2*zk) - 1.0L/2.0L*inter473*(-2*yi + 2*yk);
            auto inter451 = -1.0L/2.0L*inter468*(2*xi - 2*xj) - 1.0L/2.0L*inter474*(-2*yi + 2*yj);
            auto inter450 = -3.0L/2.0L*inter469*(-2*xj + 2*xl) - 3.0L/2.0L*inter472*(2*yj - 2*yl);
            auto inter449 = -3.0L/2.0L*inter473*(-2*xi + 2*xj) - 3.0L/2.0L*inter474*(2*zi - 2*zj);
            auto inter448 = -3.0L/2.0L*inter473*(2*xi - 2*xk) - 3.0L/2.0L*inter474*(-2*zi + 2*zk);
            auto inter447 = -3.0L/2.0L*inter468*(-2*zi + 2*zj) - 3.0L/2.0L*inter473*(2*yi - 2*yj);
            auto inter446 = -3.0L/2.0L*inter468*(2*xj - 2*xk) - 3.0L/2.0L*inter474*(-2*yj + 2*yk);
            auto inter445 = -3.0L/2.0L*inter469*(2*xk - 2*xl) - 3.0L/2.0L*inter472*(-2*yk + 2*yl);
            auto inter444 = -1.0L/2.0L*inter471*(2*xj - 2*xl) - 1.0L/2.0L*inter472*(-2*zj + 2*zl);
            auto inter443 = -3.0L/2.0L*inter471*(-2*xj + 2*xk) - 3.0L/2.0L*inter472*(2*zj - 2*zk);
            auto inter442 = -3.0L/2.0L*inter469*(-2*zj + 2*zk) - 3.0L/2.0L*inter471*(2*yj - 2*yk);
            auto inter441 = -1.0L/2.0L*inter469*(2*xj - 2*xk) - 1.0L/2.0L*inter472*(-2*yj + 2*yk);
            auto inter440 = -3.0L/2.0L*inter471*(-2*xk + 2*xl) - 3.0L/2.0L*inter472*(2*zk - 2*zl);
            auto inter439 = -1.0L/2.0L*inter469*(2*xk - 2*xl) - 1.0L/2.0L*inter472*(-2*yk + 2*yl);
            auto inter438 = -3.0L/2.0L*inter468*(-2*xi + 2*xk) - 3.0L/2.0L*inter474*(2*yi - 2*yk);
            auto inter437 = inter471*(-xi + xj) + inter472*(zi - zj) + inter473*(xj - xl) + inter474*(-zj + zl);
            auto inter436 = inter471*(xi - xk) + inter472*(-zi + zk) + inter473*(-xk + xl) + inter474*(zk - zl);
            auto inter435 = -1.0L/2.0L*inter469*(-2*zj + 2*zk) - 1.0L/2.0L*inter471*(2*yj - 2*yk);
            auto inter434 = inter469*(-zj + zk) + inter471*(yj - yk);
            auto inter433 = -1.0L/2.0L*inter471*(-2*xk + 2*xl) - 1.0L/2.0L*inter472*(2*zk - 2*zl);
            auto inter432 = -1.0L/2.0L*inter469*(2*zj - 2*zl) - 1.0L/2.0L*inter471*(-2*yj + 2*yl);
            auto inter431 = inter468*(-zj + zk) + inter473*(yj - yk);
            auto inter430 = inter473*(-xj + xk) + inter474*(zj - zk);
            auto inter429 = -1.0L/2.0L*inter468*(-2*xi + 2*xk) - 1.0L/2.0L*inter474*(2*yi - 2*yk);
            auto inter428 = -1.0L/2.0L*inter473*(-2*xj + 2*xk) - 1.0L/2.0L*inter474*(2*zj - 2*zk);
            auto inter427 = -3.0L/2.0L*inter473*(-2*xj + 2*xk) - 3.0L/2.0L*inter474*(2*zj - 2*zk);
            auto inter426 = inter469*(xj - xk) + inter472*(-yj + yk);
            auto inter425 = -1.0L/2.0L*inter471*(-2*xj + 2*xk) - 1.0L/2.0L*inter472*(2*zj - 2*zk);
            auto inter424 = pow(inter468, 2) + pow(inter473, 2) + pow(inter474, 2);
            auto inter423 = inter471*(-xj + xk) + inter472*(zj - zk);
            auto inter422 = -1.0L/2.0L*inter473*(-2*xi + 2*xj) - 1.0L/2.0L*inter474*(2*zi - 2*zj);
            auto inter421 = inter468*(xj - xk) + inter474*(-yj + yk);
            auto inter420 = -3.0L/2.0L*inter468*(-2*zj + 2*zk) - 3.0L/2.0L*inter473*(2*yj - 2*yk);
            auto inter419 = -1.0L/2.0L*inter469*(-2*zk + 2*zl) - 1.0L/2.0L*inter471*(2*yk - 2*yl);
            auto inter418 = -3.0L/2.0L*inter468*(2*xi - 2*xj) - 3.0L/2.0L*inter474*(-2*yi + 2*yj);
            auto inter417 = -1.0L/2.0L*inter468*(-2*zj + 2*zk) - 1.0L/2.0L*inter473*(2*yj - 2*yk);
            auto inter416 = pow(inter424, -2);
            auto inter415 = pow(inter424, -1.0L/2.0L);
            auto inter414 = pow(inter424, -3.0L/2.0L);
            auto inter413 = 1.0/inter454;
            auto inter412 = pow(inter454, -2);
            auto inter411 = pow(inter424, -5.0L/2.0L);
            auto inter410 = 1.0/inter424;
            auto inter409 = pow(inter453, 2);
            auto inter408 = pow(inter454, -5.0L/2.0L);
            auto inter407 = pow(inter454, -1.0L/2.0L);
            auto inter406 = pow(inter454, -3.0L/2.0L);
            auto inter405 = inter407*inter414*inter434*inter455;
            auto inter404 = inter407*inter414*inter422*inter423;
            auto inter403 = inter406*inter414*inter432*inter451*inter453;
            auto inter402 = inter406*inter415*inter436*inter441;
            auto inter401 = inter407*inter414*inter451*inter460;
            auto inter400 = inter407*inter414*inter423*inter452;
            auto inter399 = inter407*inter415*(-xj + xk)*(yj - yk);
            auto inter398 = inter407*inter415*(inter479 + inter490 + (-yj + yk)*(zi - zj));
            auto inter397 = inter406*inter414*inter425*inter452*inter453;
            auto inter396 = inter407*inter414*inter430*inter459;
            auto inter395 = inter407*inter415*(inter477 + inter491 + inter492 + inter496 + (xi - xj)*(-zk + zl) + (-xj + xl)*(zi - zk));
            auto inter394 = inter406*inter414*inter435*inter453*inter459;
            auto inter393 = inter406*inter415*inter444*inter458;
            auto inter392 = inter407*inter414*inter423*inter461;
            auto inter391 = inter407*inter415*(inter478 + inter484 + (-xj + xk)*(-yj + yl));
            auto inter390 = inter406*inter415*inter419*inter462;
            auto inter389 = inter406*inter415*inter432*inter434;
            auto inter388 = inter407*inter415*((xi - xj)*(xj - xk) + (-yi + yj)*(-yj + yk));
            auto inter387 = inter406*inter415*inter423*inter439;
            auto inter386 = inter406*inter415*inter430*inter466;
            auto inter385 = inter407*inter414*inter430*inter452;
            auto inter384 = inter406*inter414*inter441*inter452*inter453;
            auto inter383 = inter406*inter415*inter419*inter430;
            auto inter382 = inter407*inter414*inter437*inter452;
            auto inter381 = inter407*inter415*(inter481 + inter487 + (yj - yl)*(zj - zk));
            auto inter380 = inter406*inter415*inter458*inter466;
            auto inter379 = inter407*inter414*inter426*inter452;
            auto inter378 = inter407*inter414*inter421*inter429;
            auto inter377 = inter407*inter415*(inter485 + inter486 + (-xj + xl)*(-zj + zk));
            auto inter376 = inter406*inter415*inter433*inter434;
            auto inter375 = inter407*inter414*inter417*inter423;
            auto inter374 = inter406*inter414*inter429*inter441*inter453;
            auto inter373 = inter407*inter414*inter426*inter461;
            auto inter372 = inter407*inter415*((-xi + xj)*(-xj + xk) + (zi - zj)*(zj - zk));
            auto inter371 = inter406*inter414*inter439*inter452*inter453;
            auto inter370 = inter407*inter415*((xj - xk)*(xk - xl) + (-yj + yk)*(-yk + yl));
            auto inter369 = inter406*inter414*inter428*inter432*inter453;
            auto inter368 = inter406*inter415*inter431*inter432;
            auto inter367 = inter406*inter414*inter419*inter453*inter455;
            auto inter366 = inter407*inter415*((-xj + xk)*(xj - xl) + (-zj + zl)*(zj - zk));
            auto inter365 = inter406*inter415*inter426*inter432;
            auto inter364 = inter407*inter414*inter422*inter460;
            auto inter363 = inter407*inter414*inter422*inter436;
            auto inter362 = inter407*inter414*inter421*inter452;
            auto inter361 = inter406*inter414*inter452*inter453*inter466;
            auto inter360 = inter407*inter414*inter421*inter451;
            auto inter359 = inter406*inter414*inter433*inter453*inter455;
            auto inter358 = inter406*inter415*inter441*inter462;
            auto inter357 = inter406*inter415*inter430*inter432;
            auto inter356 = inter406*inter415*inter432*inter462;
            auto inter355 = inter407*inter414*inter426*inter451;
            auto inter354 = inter406*inter414*inter422*inter453*inter466;
            auto inter353 = inter407*inter414*inter426*inter428;
            auto inter352 = inter407*inter415*(inter493 + inter494 + inter495 + inter499 + (xi - xk)*(-yj + yl) + (-xk + xl)*(yi - yj));
            auto inter351 = inter407*inter414*inter429*inter430;
            auto inter350 = inter406*inter415*inter419*inter423;
            auto inter349 = inter406*inter415*inter436*inter439;
            auto inter348 = inter407*inter414*inter452*inter462;
            auto inter347 = inter406*inter414*inter453*inter461*inter466;
            auto inter346 = inter406*inter415*inter435*inter460;
            auto inter345 = inter407*inter414*inter461*inter462;
            auto inter344 = inter406*inter415*inter425*inter436;
            auto inter343 = inter406*inter414*inter419*inter429*inter453;
            auto inter342 = inter407*inter414*inter426*inter429;
            auto inter341 = inter407*inter415*((-xj + xk)*(-xk + xl) + (zj - zk)*(zk - zl));
            auto inter340 = inter407*inter415*((yj - yk)*(yk - yl) + (-zj + zk)*(-zk + zl));
            auto inter339 = inter406*inter414*inter422*inter439*inter453;
            auto inter338 = inter406*inter414*inter428*inter433*inter453;
            auto inter337 = inter406*inter415*inter441*inter465;
            auto inter336 = inter407*inter414*inter455*inter465;
            auto inter335 = inter407*inter415*((-xi + xk)*(-xj + xl) + (xi - xj)*(xk - xl) + (-yi + yj)*(-yk + yl) + (yi - yk)*(yj - yl));
            auto inter334 = inter406*inter415*inter433*inter465;
            auto inter333 = inter407*inter414*inter421*inter459;
            auto inter332 = inter407*inter415*((-yj + yl)*(yj - yk) + (-zj + zk)*(zj - zl));
            auto inter331 = inter407*inter414*inter437*inter461;
            auto inter330 = inter407*inter415*(inter489 + inter498 + (-yj + yk)*(-zj + zl));
            auto inter329 = inter407*inter414*inter428*inter462;
            auto inter328 = inter406*inter415*inter421*inter432;
            auto inter327 = inter406*inter415*inter431*inter439;
            auto inter326 = inter407*inter414*inter417*inter436;
            auto inter325 = inter407*inter415*((xi - xk)*(-xj + xk) + (-zi + zk)*(zj - zk));
            auto inter324 = inter406*inter415*inter434*inter444;
            auto inter323 = inter406*inter415*inter419*inter437;
            auto inter322 = inter406*inter415*inter419*inter460;
            auto inter321 = inter406*inter415*inter421*inter435;
            auto inter320 = inter407*inter414*inter436*inter455;
            auto inter319 = inter407*inter415*(inter477 + inter492 + (xk - xl)*(-zj + zk));
            auto inter318 = inter406*inter414*inter419*inter453*inter461;
            auto inter317 = inter406*inter414*inter422*inter425*inter453;
            auto inter316 = inter406*inter415*inter436*inter444;
            auto inter315 = inter406*inter415*inter430*inter441;
            auto inter314 = inter406*inter414*inter441*inter453*inter461;
            auto inter313 = inter407*inter415*((xi - xk)*(yk - yl) + (-xk + xl)*(-yi + yk));
            auto inter312 = inter407*inter415*(inter482 + inter488 + (-yi + yj)*(zj - zk));
            auto inter311 = inter407*inter414*inter430*inter451;
            auto inter310 = inter406*inter414*inter432*inter452*inter453;
            auto inter309 = inter407*inter414*inter422*inter426;
            auto inter308 = inter407*inter414*inter423*inter429;
            auto inter307 = inter407*inter414*inter431*inter451;
            auto inter306 = inter406*inter415*inter425*inter431;
            auto inter305 = inter406*inter415*inter426*inter466;
            auto inter304 = inter407*inter414*inter434*inter459;
            auto inter303 = inter406*inter415*inter435*inter458;
            auto inter302 = inter407*inter415*(inter480 + inter497 + (xi - xj)*(-zj + zk));
            auto inter301 = inter407*inter414*inter422*inter465;
            auto inter300 = inter406*inter414*inter419*inter422*inter453;
            auto inter299 = inter407*inter414*inter417*inter437;
            auto inter298 = inter406*inter414*inter432*inter453*inter455;
            auto inter297 = inter407*inter415*((-yi + yk)*(yj - yk) + (zi - zk)*(-zj + zk));
            auto inter296 = inter406*inter415*inter435*inter462;
            auto inter295 = inter406*inter414*inter425*inter453*inter461;
            auto inter294 = inter406*inter415*inter431*inter444;
            auto inter293 = inter407*inter414*inter422*inter434;
            auto inter292 = inter407*inter414*inter437*inter451;
            auto inter291 = inter406*inter415*inter435*inter465;
            auto inter290 = inter406*inter414*inter429*inter453*inter466;
            auto inter289 = inter406*inter415*inter437*inter441;
            auto inter288 = inter406*inter414*inter439*inter453*inter455;
            auto inter287 = inter407*inter414*inter428*inter436;
            auto inter286 = inter407*inter415*(inter479 + inter489 + inter490 + inter498 + (-yi + yj)*(zk - zl) + (yj - yl)*(-zi + zk));
            auto inter285 = inter407*inter414*inter429*inter458;
            auto inter284 = inter407*inter414*inter429*inter436;
            auto inter283 = inter407*inter414*inter431*inter452;
            auto inter282 = inter406*inter415*inter465*inter466;
            auto inter281 = inter406*inter415*inter430*inter433;
            auto inter280 = inter407*inter415*(inter481 + inter482 + inter487 + inter488 + (yi - yk)*(-zj + zl) + (-yk + yl)*(zi - zj));
            auto inter279 = inter407*inter415*(inter495 + inter499 + (-xj + xk)*(-yi + yk));
            auto inter278 = inter406*inter415*inter435*inter436;
            auto inter277 = inter407*inter414*inter428*inter437;
            auto inter276 = inter407*inter415*((-xi + xk)*(xj - xk) + (yi - yk)*(-yj + yk));
            auto inter275 = inter406*inter415*inter437*inter439;
            auto inter274 = inter406*inter414*inter433*inter452*inter453;
            auto inter273 = inter406*inter414*inter433*inter453*inter459;
            auto inter272 = inter407*inter414*inter423*inter451;
            auto inter271 = inter407*inter414*inter434*inter461;
            auto inter270 = inter406*inter414*inter444*inter453*inter461;
            auto inter269 = inter406*inter415*inter425*inter458;
            auto inter268 = inter406*inter415*inter444*inter460;
            auto inter267 = inter406*inter415*inter421*inter444;
            auto inter266 = inter406*inter415*inter425*inter465;
            auto inter265 = inter406*inter415*inter431*inter441;
            auto inter264 = inter406*inter414*inter435*inter451*inter453;
            auto inter263 = inter407*inter415*(inter478 + inter483 + inter484 + inter500 + (-xi + xj)*(yk - yl) + (xj - xl)*(-yi + yk));
            auto inter262 = inter407*inter414*inter455*inter458;
            auto inter261 = inter406*inter414*inter444*inter452*inter453;
            auto inter260 = inter406*inter415*inter439*inter458;
            auto inter259 = inter407*inter415*((-xi + xj)*(-xk + xl) + (xi - xk)*(xj - xl) + (-zi + zk)*(-zj + zl) + (zi - zj)*(zk - zl));
            auto inter258 = inter407*inter415*((-xj + xl)*(xj - xk) + (-yj + yk)*(yj - yl));
            auto inter257 = inter406*inter414*inter453*inter459*inter466;
            auto inter256 = inter406*inter415*inter421*inter439;
            auto inter255 = inter406*inter415*inter441*inter460;
            auto inter254 = inter406*inter414*inter441*inter453*inter459;
            auto inter253 = inter406*inter415*inter421*inter425;
            auto inter252 = inter406*inter415*inter434*inter466;
            auto inter251 = inter407*inter414*inter417*inter462;
            auto inter250 = inter406*inter415*inter433*inter462;
            auto inter249 = inter407*inter415*(inter485 + inter486 + (xj - xk)*(-zk + zl));
            auto inter248 = inter406*inter415*inter430*inter439;
            auto inter247 = inter407*inter415*((-xi + xk)*(-zk + zl) + (xk - xl)*(zi - zk));
            auto inter246 = inter407*inter414*inter459*inter460;
            auto inter245 = inter407*inter415*((yi - yk)*(zk - zl) + (-yk + yl)*(-zi + zk));
            auto inter244 = inter407*inter414*inter421*inter461;
            auto inter243 = inter406*inter414*inter417*inter439*inter453;
            auto inter242 = inter406*inter415*inter444*inter462;
            auto inter241 = inter406*inter415*inter423*inter433;
            auto inter240 = inter406*inter415*inter426*inter439;
            auto inter239 = inter406*inter415*inter421*inter433;
            auto inter238 = inter407*inter414*inter459*inter465;
            auto inter237 = inter407*inter415*((-xi + xj)*(-yj + yl) + (xj - xl)*(yi - yj));
            auto inter236 = inter406*inter415*inter432*inter436;
            auto inter235 = inter406*inter415*inter436*inter466;
            auto inter234 = inter406*inter415*inter434*inter439;
            auto inter233 = inter407*inter414*inter459*inter462;
            auto inter232 = inter406*inter414*inter429*inter432*inter453;
            auto inter231 = inter407*inter414*inter423*inter459;
            auto inter230 = inter406*inter415*inter432*inter465;
            auto inter229 = inter407*inter414*inter421*inter422;
            auto inter228 = inter407*inter414*inter434*inter451;
            auto inter227 = inter406*inter414*inter439*inter451*inter453;
            auto inter226 = inter406*inter415*inter421*inter466;
            auto inter225 = inter407*inter414*inter429*inter434;
            auto inter224 = inter407*inter415*(xj - xk)*(-zj + zk);
            auto inter223 = inter406*inter415*inter419*inter421;
            auto inter222 = inter407*inter415*(inter478 + inter484 + (-xk + xl)*(yj - yk));
            auto inter221 = inter406*inter415*inter433*inter460;
            auto inter220 = inter406*inter414*inter439*inter453*inter459;
            auto inter219 = inter406*inter415*inter433*inter437;
            auto inter218 = inter407*inter414*inter428*inter434;
            auto inter217 = inter406*inter414*inter428*inter444*inter453;
            auto inter216 = inter407*inter415*(inter491 + inter496 + (-xi + xk)*(-zj + zk));
            auto inter215 = inter406*inter414*inter428*inter453*inter466;
            auto inter214 = inter406*inter415*inter425*inter437;
            auto inter213 = inter407*inter414*inter429*inter465;
            auto inter212 = inter406*inter415*inter439*inter465;
            auto inter211 = inter406*inter415*inter441*inter458;
            auto inter210 = inter407*inter415*(inter495 + inter499 + (-xi + xj)*(yj - yk));
            auto inter209 = inter407*inter414*inter458*inter461;
            auto inter208 = inter407*inter415*(inter477 + inter492 + (xj - xk)*(zj - zl));
            auto inter207 = inter407*inter414*inter426*inter459;
            auto inter206 = inter407*inter414*inter417*inter426;
            auto inter205 = inter406*inter414*inter425*inter429*inter453;
            auto inter204 = inter406*inter414*inter417*inter433*inter453;
            auto inter203 = inter407*inter415*((xi - xj)*(zj - zl) + (-xj + xl)*(-zi + zj));
            auto inter202 = inter407*inter414*inter428*inter465;
            auto inter201 = inter406*inter415*inter423*inter466;
            auto inter200 = inter406*inter414*inter422*inter435*inter453;
            auto inter199 = inter407*inter415*(-yj + yk)*(zj - zk);
            auto inter198 = inter407*inter414*inter451*inter465;
            auto inter197 = inter407*inter414*inter422*inter430;
            auto inter196 = inter407*inter414*inter455*inter462;
            auto inter195 = inter406*inter414*inter444*inter453*inter455;
            auto inter194 = inter406*inter415*inter435*inter437;
            auto inter193 = inter406*inter415*inter419*inter434;
            auto inter192 = inter406*inter415*inter423*inter432;
            auto inter191 = inter406*inter414*inter419*inter453*inter459;
            auto inter190 = inter406*inter415*inter437*inter466;
            auto inter189 = inter406*inter415*inter419*inter458;
            auto inter188 = inter406*inter415*inter426*inter444;
            auto inter187 = inter407*inter414*inter436*inter452;
            auto inter186 = inter407*inter415*(inter480 + inter497 + (xj - xk)*(zi - zk));
            auto inter185 = inter406*inter414*inter444*inter453*inter459;
            auto inter184 = inter407*inter414*inter461*inter465;
            auto inter183 = inter406*inter415*inter432*inter437;
            auto inter182 = inter406*inter415*inter432*inter460;
            auto inter181 = inter407*inter415*(inter491 + inter496 + (xj - xk)*(-zi + zj));
            auto inter180 = inter407*inter414*inter455*inter460;
            auto inter179 = inter407*inter414*inter429*inter437;
            auto inter178 = inter407*inter415*(inter480 + inter485 + inter486 + inter497 + (-xi + xk)*(zj - zl) + (xk - xl)*(-zi + zj));
            auto inter177 = inter407*inter414*inter436*inter459;
            auto inter176 = inter407*inter414*inter422*inter431;
            auto inter175 = inter407*inter414*inter417*inter458;
            auto inter174 = inter407*inter414*inter417*inter460;
            auto inter173 = inter406*inter415*inter439*inter462;
            auto inter172 = inter407*inter415*(inter482 + inter488 + (-yj + yk)*(-zi + zk));
            auto inter171 = inter406*inter415*inter460*inter466;
            auto inter170 = inter406*inter415*inter419*inter426;
            auto inter169 = inter407*inter414*inter452*inter458;
            auto inter168 = inter407*inter414*inter436*inter451;
            auto inter167 = inter407*inter415*((yi - yj)*(yj - yk) + (-zi + zj)*(-zj + zk));
            auto inter166 = inter406*inter414*inter439*inter453*inter461;
            auto inter165 = inter406*inter414*inter425*inter451*inter453;
            auto inter164 = inter406*inter414*inter417*inter432*inter453;
            auto inter163 = inter406*inter415*inter426*inter433;
            auto inter162 = inter406*inter415*inter430*inter444;
            auto inter161 = inter406*inter414*inter433*inter451*inter453;
            auto inter160 = inter406*inter415*inter431*inter433;
            auto inter159 = inter406*inter415*inter425*inter462;
            auto inter158 = inter406*inter414*inter429*inter444*inter453;
            auto inter157 = inter406*inter414*inter422*inter433*inter453;
            auto inter156 = inter406*inter414*inter435*inter452*inter453;
            auto inter155 = inter406*inter414*inter428*inter439*inter453;
            auto inter154 = inter407*inter415*((-yi + yk)*(-yj + yl) + (yi - yj)*(yk - yl) + (-zi + zj)*(-zk + zl) + (zi - zk)*(zj - zl));
            auto inter153 = inter406*inter414*inter422*inter441*inter453;
            auto inter152 = inter407*inter414*inter451*inter458;
            auto inter151 = inter406*inter414*inter432*inter453*inter461;
            auto inter150 = inter407*inter414*inter428*inter460;
            auto inter149 = inter406*inter414*inter429*inter435*inter453;
            auto inter148 = inter407*inter414*inter428*inter458;
            auto inter147 = inter406*inter414*inter441*inter451*inter453;
            auto inter146 = inter406*inter415*inter430*inter435;
            auto inter145 = inter407*inter415*((-yi + yj)*(-zj + zl) + (yj - yl)*(zi - zj));
            auto inter144 = inter407*inter415*(inter481 + inter487 + (-yj + yk)*(zk - zl));
            auto inter143 = inter406*inter415*inter419*inter431;
            auto inter142 = inter407*inter414*inter429*inter462;
            auto inter141 = inter407*inter414*inter437*inter455;
            auto inter140 = inter407*inter415*(inter483 + inter500 + (-xj + xk)*(yi - yj));
            auto inter139 = inter407*inter414*inter430*inter461;
            auto inter138 = inter406*inter414*inter444*inter451*inter453;
            auto inter137 = inter406*inter414*inter429*inter433*inter453;
            auto inter136 = inter406*inter414*inter417*inter453*inter466;
            auto inter135 = inter406*inter414*inter419*inter451*inter453;
            auto inter134 = inter407*inter415*(inter489 + inter498 + (-yk + yl)*(zj - zk));
            auto inter133 = inter407*inter415*(inter493 + inter494 + (xj - xl)*(yj - yk));
            auto inter132 = inter406*inter414*inter417*inter444*inter453;
            auto inter131 = inter406*inter415*inter431*inter466;
            auto inter130 = inter407*inter414*inter434*inter452;
            auto inter129 = inter407*inter414*inter431*inter461;
            auto inter128 = inter406*inter415*inter419*inter436;
            auto inter127 = inter407*inter414*inter429*inter431;
            auto inter126 = inter407*inter414*inter460*inter461;
            auto inter125 = inter406*inter415*inter433*inter458;
            auto inter124 = inter406*inter415*inter444*inter465;
            auto inter123 = inter407*inter414*inter431*inter459;
            auto inter122 = inter407*inter414*inter423*inter455;
            auto inter121 = inter407*inter415*(inter479 + inter490 + (yi - yk)*(zj - zk));
            auto inter120 = inter407*inter414*inter452*inter460;
            auto inter119 = inter407*inter414*inter422*inter462;
            auto inter118 = inter406*inter415*inter423*inter444;
            auto inter117 = inter406*inter414*inter435*inter453*inter461;
            auto inter116 = inter406*inter414*inter422*inter432*inter453;
            auto inter115 = inter406*inter414*inter453*inter455*inter466;
            auto inter114 = inter407*inter414*inter422*inter458;
            auto inter113 = inter407*inter414*inter417*inter465;
            auto inter112 = inter406*inter415*inter425*inter460;
            auto inter111 = inter406*inter414*inter425*inter453*inter459;
            auto inter110 = inter407*inter415*(inter493 + inter494 + (-xj + xk)*(yk - yl));
            auto inter109 = inter406*inter414*inter419*inter428*inter453;
            auto inter108 = inter407*inter414*inter437*inter459;
            auto inter107 = inter406*inter414*inter417*inter419*inter453;
            auto inter106 = inter407*inter415*(inter483 + inter500 + (xi - xk)*(yj - yk));
            auto inter105 = (1.0L/2.0L)*inter409*inter413*inter416*(-inter473*(-2*xj + 2*xk) - inter474*(2*zj - 2*zk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter471*(-xj + xk) + 2*inter472*(zj - zk));
            auto inter104 = inter407*inter414*inter453*inter455 + inter407*inter415*inter426;
            auto inter103 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter471*(-2*xk + 2*xl) - inter472*(2*zk - 2*zl)) + (1.0L/2.0L)*inter409*inter413*inter416*(-inter473*(2*xi - 2*xk) - inter474*(-2*zi + 2*zk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter471*(xi - xk) + 2*inter472*(-zi + zk) + 2*inter473*(-xk + xl) + 2*inter474*(zk - zl));
            auto inter102 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter469*(-2*xj + 2*xl) - inter472*(2*yj - 2*yl)) + (1.0L/2.0L)*inter409*inter413*inter416*(-inter468*(2*xi - 2*xj) - inter474*(-2*yi + 2*yj)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter468*(-xj + xl) + 2*inter469*(xi - xj) + 2*inter472*(-yi + yj) + 2*inter474*(yj - yl));
            auto inter101 = (1.0L/2.0L)*inter409*inter413*inter416*(-inter468*(-2*zj + 2*zk) - inter473*(2*yj - 2*yk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter469*(-zj + zk) + 2*inter471*(yj - yk));
            auto inter100 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter469*(2*xk - 2*xl) - inter472*(-2*yk + 2*yl)) + (1.0L/2.0L)*inter409*inter413*inter416*(-inter468*(-2*xi + 2*xk) - inter474*(2*yi - 2*yk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter468*(xk - xl) + 2*inter469*(-xi + xk) + 2*inter472*(yi - yk) + 2*inter474*(-yk + yl));
            auto inter99 = inter406*inter415*inter435*inter453 + inter407*inter415*inter431;
            auto inter98 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter469*(2*xj - 2*xk) - inter472*(-2*yj + 2*yk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter468*(xj - xk) + 2*inter474*(-yj + yk));
            auto inter97 = inter406*inter415*inter425*inter453 + inter407*inter415*inter430;
            auto inter96 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter469*(-2*zk + 2*zl) - inter471*(2*yk - 2*yl)) + (1.0L/2.0L)*inter409*inter413*inter416*(-inter468*(2*zi - 2*zk) - inter473*(-2*yi + 2*yk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter468*(-zk + zl) + 2*inter469*(zi - zk) + 2*inter471*(-yi + yk) + 2*inter473*(yk - yl));
            auto inter95 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter469*(2*zj - 2*zl) - inter471*(-2*yj + 2*yl)) + (1.0L/2.0L)*inter409*inter413*inter416*(-inter468*(-2*zi + 2*zj) - inter473*(2*yi - 2*yj)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter468*(zj - zl) + 2*inter469*(-zi + zj) + 2*inter471*(yi - yj) + 2*inter473*(-yj + yl));
            auto inter94 = inter407*inter414*inter428*inter453 + inter407*inter415*inter423;
            auto inter93 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter469*(-2*zj + 2*zk) - inter471*(2*yj - 2*yk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter468*(-zj + zk) + 2*inter473*(yj - yk));
            auto inter92 = inter407*inter414*inter417*inter453 + inter407*inter415*inter434;
            auto inter91 = inter406*inter415*inter441*inter453 + inter407*inter415*inter421;
            auto inter90 = -inter409*inter410*inter413 + 1;
            auto inter89 = inter406*inter415*inter433*inter453 + inter407*inter414*inter453*inter461 + inter407*inter415*inter436;
            auto inter88 = (1.0L/2.0L)*inter409*inter413*inter416*(-inter468*(2*xj - 2*xk) - inter474*(-2*yj + 2*yk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter469*(xj - xk) + 2*inter472*(-yj + yk));
            auto inter87 = inter406*inter415*inter432*inter453 + inter407*inter414*inter453*inter459 + inter407*inter415*inter458;
            auto inter86 = inter406*inter415*inter444*inter453 + inter407*inter414*inter422*inter453 + inter407*inter415*inter437;
            auto inter85 = inter406*inter415*inter419*inter453 + inter407*inter414*inter452*inter453 + inter407*inter415*inter465;
            auto inter84 = inter406*inter415*inter453*inter466 + inter407*inter414*inter451*inter453 + inter407*inter415*inter462;
            auto inter83 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter471*(-2*xj + 2*xk) - inter472*(2*zj - 2*zk)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter473*(-xj + xk) + 2*inter474*(zj - zk));
            auto inter82 = (1.0L/2.0L)*inter409*inter410*inter412*(-inter471*(2*xj - 2*xl) - inter472*(-2*zj + 2*zl)) + (1.0L/2.0L)*inter409*inter413*inter416*(-inter473*(-2*xi + 2*xj) - inter474*(2*zi - 2*zj)) + (1.0L/2.0L)*inter410*inter413*inter453*(2*inter471*(-xi + xj) + 2*inter472*(zi - zj) + 2*inter473*(xj - xl) + 2*inter474*(-zj + zl));
            auto inter81 = inter406*inter415*inter439*inter453 + inter407*inter414*inter429*inter453 + inter407*inter415*inter460;
            auto inter80 = pow(inter90, -3.0L/2.0L);
            auto inter79 = 1.0/inter90;
            auto inter78 = pow(inter90, -1.0L/2.0L);
            auto inter77 = phi0 - pn*acos(inter407*inter415*inter453);
            auto inter76 = cos(inter77);
            auto inter75 = sin(inter77);
            auto inter74 = -inter75*inter78*k_torsion*pn*(inter399 + inter406*inter414*inter417*inter425*inter453 + inter406*inter415*inter425*inter434 + inter407*inter414*inter417*inter430);
            auto inter73 = -inter76*inter79*inter91*inter97*k_torsion*pow(pn, 2);
            auto inter72 = -inter76*inter79*inter86*inter99*k_torsion*pow(pn, 2);
            auto inter71 = -inter76*inter79*inter81*inter86*k_torsion*pow(pn, 2);
            auto inter70 = -inter76*inter79*inter86*inter89*k_torsion*pow(pn, 2);
            auto inter69 = -inter76*inter79*inter81*inter89*k_torsion*pow(pn, 2);
            auto inter68 = -inter76*inter79*inter81*inter91*k_torsion*pow(pn, 2);
            auto inter67 = -inter76*inter79*inter91*inter92*k_torsion*pow(pn, 2);
            auto inter66 = -inter104*inter76*inter79*inter85*k_torsion*pow(pn, 2);
            auto inter65 = -inter75*inter78*k_torsion*pn*(inter199 + inter406*inter414*inter428*inter441*inter453 + inter406*inter415*inter423*inter441 + inter407*inter414*inter421*inter428);
            auto inter64 = -inter76*inter79*inter87*inter92*k_torsion*pow(pn, 2);
            auto inter63 = -inter76*inter79*inter85*inter86*k_torsion*pow(pn, 2);
            auto inter62 = -inter76*inter79*inter89*inter91*k_torsion*pow(pn, 2);
            auto inter61 = -inter76*inter79*inter84*inter92*k_torsion*pow(pn, 2);
            auto inter60 = -inter104*inter76*inter79*inter94*k_torsion*pow(pn, 2);
            auto inter59 = -inter76*inter79*inter85*inter97*k_torsion*pow(pn, 2);
            auto inter58 = -inter76*inter79*inter86*inter92*k_torsion*pow(pn, 2);
            auto inter57 = -inter76*inter79*inter91*inter94*k_torsion*pow(pn, 2);
            auto inter56 = -inter76*inter79*inter85*inter87*k_torsion*pow(pn, 2);
            auto inter55 = -inter76*inter79*inter87*inter89*k_torsion*pow(pn, 2);
            auto inter54 = -inter76*inter79*inter86*inter91*k_torsion*pow(pn, 2);
            auto inter53 = -inter75*inter78*k_torsion*pn*(inter224 + inter406*inter414*inter417*inter441*inter453 + inter406*inter415*inter434*inter441 + inter407*inter414*inter417*inter421);
            auto inter52 = -inter76*inter79*inter85*inter94*k_torsion*pow(pn, 2);
            auto inter51 = -inter75*inter78*k_torsion*pn*(inter406*inter414*inter417*inter435*inter453 + inter406*inter415*inter434*inter435 + inter407*inter414*inter417*inter431 + inter407*inter415*(pow(yj - yk, 2) + pow(-zj + zk, 2)));
            auto inter50 = -inter76*inter79*inter91*inter99*k_torsion*pow(pn, 2);
            auto inter49 = -inter76*inter79*inter86*inter87*k_torsion*pow(pn, 2);
            auto inter48 = -inter76*inter79*inter87*inter97*k_torsion*pow(pn, 2);
            auto inter47 = -inter76*inter79*inter89*inter92*k_torsion*pow(pn, 2);
            auto inter46 = -inter76*inter79*inter85*inter99*k_torsion*pow(pn, 2);
            auto inter45 = -inter76*inter79*inter85*inter92*k_torsion*pow(pn, 2);
            auto inter44 = -inter76*inter79*inter81*inter97*k_torsion*pow(pn, 2);
            auto inter43 = -inter75*inter78*k_torsion*pn*(inter406*inter414*inter441*inter453*inter455 + inter406*inter415*inter426*inter441 + inter407*inter414*inter421*inter455 + inter407*inter415*(pow(xj - xk, 2) + pow(-yj + yk, 2)));
            auto inter42 = -inter76*inter79*inter84*inter85*k_torsion*pow(pn, 2);
            auto inter41 = -inter76*inter79*inter87*inter99*k_torsion*pow(pn, 2);
            auto inter40 = -inter76*inter79*inter85*inter89*k_torsion*pow(pn, 2);
            auto inter39 = -inter76*inter79*inter85*inter91*k_torsion*pow(pn, 2);
            auto inter38 = -inter104*inter76*inter79*inter81*k_torsion*pow(pn, 2);
            auto inter37 = -inter104*inter76*inter79*inter86*k_torsion*pow(pn, 2);
            auto inter36 = -inter76*inter79*inter81*inter84*k_torsion*pow(pn, 2);
            auto inter35 = -inter76*inter79*inter84*inter86*k_torsion*pow(pn, 2);
            auto inter34 = -inter104*inter76*inter79*inter91*k_torsion*pow(pn, 2);
            auto inter33 = -inter76*inter79*inter84*inter94*k_torsion*pow(pn, 2);
            auto inter32 = -inter75*inter78*k_torsion*pn*(inter399 + inter406*inter414*inter428*inter435*inter453 + inter406*inter415*inter423*inter435 + inter407*inter414*inter428*inter431);
            auto inter31 = -inter76*inter79*inter89*inter99*k_torsion*pow(pn, 2);
            auto inter30 = -inter76*inter79*inter87*inter94*k_torsion*pow(pn, 2);
            auto inter29 = -inter76*inter79*inter84*inter97*k_torsion*pow(pn, 2);
            auto inter28 = -inter76*inter79*inter94*inter97*k_torsion*pow(pn, 2);
            auto inter27 = -inter76*inter79*inter81*inter87*k_torsion*pow(pn, 2);
            auto inter26 = -inter76*inter79*inter89*inter97*k_torsion*pow(pn, 2);
            auto inter25 = -inter104*inter76*inter79*inter92*k_torsion*pow(pn, 2);
            auto inter24 = -inter76*inter79*inter81*inter85*k_torsion*pow(pn, 2);
            auto inter23 = -inter76*inter79*inter84*inter99*k_torsion*pow(pn, 2);
            auto inter22 = -inter76*inter79*inter89*inter94*k_torsion*pow(pn, 2);
            auto inter21 = -inter104*inter76*inter79*inter89*k_torsion*pow(pn, 2);
            auto inter20 = -inter76*inter79*inter92*inter97*k_torsion*pow(pn, 2);
            auto inter19 = -inter76*inter79*inter97*inter99*k_torsion*pow(pn, 2);
            auto inter18 = -inter76*inter79*inter84*inter91*k_torsion*pow(pn, 2);
            auto inter17 = -inter75*inter78*k_torsion*pn*(inter224 + inter406*inter414*inter435*inter453*inter455 + inter406*inter415*inter426*inter435 + inter407*inter414*inter431*inter455);
            auto inter16 = -inter76*inter79*inter84*inter89*k_torsion*pow(pn, 2);
            auto inter15 = -inter76*inter79*inter87*inter91*k_torsion*pow(pn, 2);
            auto inter14 = -inter76*inter79*inter94*inter99*k_torsion*pow(pn, 2);
            auto inter13 = -inter76*inter79*inter81*inter99*k_torsion*pow(pn, 2);
            auto inter12 = -inter76*inter79*inter92*inter99*k_torsion*pow(pn, 2);
            auto inter11 = -inter76*inter79*inter81*inter92*k_torsion*pow(pn, 2);
            auto inter10 = -inter104*inter76*inter79*inter87*k_torsion*pow(pn, 2);
            auto inter9 = -inter75*inter78*k_torsion*pn*(inter406*inter414*inter425*inter428*inter453 + inter406*inter415*inter423*inter425 + inter407*inter414*inter428*inter430 + inter407*inter415*(pow(-xj + xk, 2) + pow(zj - zk, 2)));
            auto inter8 = -inter104*inter76*inter79*inter84*k_torsion*pow(pn, 2);
            auto inter7 = -inter75*inter78*k_torsion*pn*(inter199 + inter406*inter414*inter425*inter453*inter455 + inter406*inter415*inter425*inter426 + inter407*inter414*inter430*inter455);
            auto inter6 = -inter104*inter76*inter79*inter99*k_torsion*pow(pn, 2);
            auto inter5 = -inter76*inter79*inter86*inter94*k_torsion*pow(pn, 2);
            auto inter4 = -inter104*inter76*inter79*inter97*k_torsion*pow(pn, 2);
            auto inter3 = -inter76*inter79*inter81*inter94*k_torsion*pow(pn, 2);
            auto inter2 = -inter76*inter79*inter92*inter94*k_torsion*pow(pn, 2);
            auto inter1 = -inter76*inter79*inter86*inter97*k_torsion*pow(pn, 2);
            auto inter0 = -inter76*inter79*inter84*inter87*k_torsion*pow(pn, 2);


            hessian.at(3*indexes[0]+0,3*indexes[0]+0) += -inter101*inter75*inter80*inter92*k_torsion*pn - inter75*inter78*k_torsion*pn*(inter407*inter411*inter417*inter420*inter453 + 2*inter407*inter414*inter417*inter434 + inter407*inter414*inter453*inter475) - inter76*inter79*pow(inter92, 2)*k_torsion*pow(pn, 2);
            hessian.at(3*indexes[0]+0,3*indexes[0]+1) += -inter105*inter75*inter80*inter92*k_torsion*pn + inter2 - inter75*inter78*k_torsion*pn*(inter218 + inter375 + inter407*inter411*inter417*inter427*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(-xj + xk)*(2*yj - 2*yk));
            hessian.at(3*indexes[0]+0,3*indexes[0]+2) += inter25 - inter75*inter78*k_torsion*pn*(inter206 + inter405 + inter407*inter411*inter417*inter446*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(xj - xk)*(-2*zj + 2*zk)) - inter75*inter80*inter88*inter92*k_torsion*pn;
            hessian.at(3*indexes[0]+1,3*indexes[0]+0) += -inter101*inter75*inter80*inter94*k_torsion*pn + inter2 - inter75*inter78*k_torsion*pn*(inter218 + inter375 + inter407*inter411*inter420*inter428*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(-2*xj + 2*xk)*(yj - yk));
            hessian.at(3*indexes[0]+1,3*indexes[0]+1) += -inter105*inter75*inter80*inter94*k_torsion*pn - inter75*inter78*k_torsion*pn*(inter407*inter411*inter427*inter428*inter453 + 2*inter407*inter414*inter423*inter428 + inter407*inter414*inter453*inter470) - inter76*inter79*pow(inter94, 2)*k_torsion*pow(pn, 2);
            hessian.at(3*indexes[0]+1,3*indexes[0]+2) += inter60 - inter75*inter78*k_torsion*pn*(inter122 + inter353 + inter407*inter411*inter428*inter446*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(-yj + yk)*(2*zj - 2*zk)) - inter75*inter80*inter88*inter94*k_torsion*pn;
            hessian.at(3*indexes[0]+2,3*indexes[0]+0) += -inter101*inter104*inter75*inter80*k_torsion*pn + inter25 - inter75*inter78*k_torsion*pn*(inter206 + inter405 + inter407*inter411*inter420*inter453*inter455 - 1.0L/2.0L*inter407*inter414*inter453*(2*xj - 2*xk)*(-zj + zk));
            hessian.at(3*indexes[0]+2,3*indexes[0]+1) += -inter104*inter105*inter75*inter80*k_torsion*pn + inter60 - inter75*inter78*k_torsion*pn*(inter122 + inter353 + inter407*inter411*inter427*inter453*inter455 - 1.0L/2.0L*inter407*inter414*inter453*(-2*yj + 2*yk)*(zj - zk));
            hessian.at(3*indexes[0]+2,3*indexes[0]+2) += -pow(inter104, 2)*inter76*inter79*k_torsion*pow(pn, 2) - inter104*inter75*inter80*inter88*k_torsion*pn - inter75*inter78*k_torsion*pn*(inter407*inter411*inter446*inter453*inter455 + 2*inter407*inter414*inter426*inter455 + inter407*inter414*inter453*inter476);
            hessian.at(3*indexes[0]+0,3*indexes[1]+0) += inter45 - inter75*inter78*k_torsion*pn*(inter107 + inter113 + inter130 + inter193 + inter340 + inter407*inter411*inter417*inter453*inter457 + inter407*inter414*inter453*(-1.0L/2.0L*(-yi + yk)*(2*yj - 2*yk) - 1.0L/2.0L*(zi - zk)*(-2*zj + 2*zk))) - inter75*inter80*inter92*inter96*k_torsion*pn;
            hessian.at(3*indexes[0]+0,3*indexes[1]+1) += -inter103*inter75*inter80*inter92*k_torsion*pn + inter47 - inter75*inter78*k_torsion*pn*(inter204 + inter222 + inter271 + inter326 + inter376 + inter407*inter411*inter417*inter448*inter453 + inter407*inter414*inter453*(inter495 + inter499 - 1.0L/2.0L*(xi - xk)*(2*yj - 2*yk)));
            hessian.at(3*indexes[0]+0,3*indexes[1]+2) += -inter100*inter75*inter80*inter92*k_torsion*pn + inter11 - inter75*inter78*k_torsion*pn*(inter174 + inter225 + inter234 + inter243 + inter319 + inter407*inter411*inter417*inter438*inter453 + inter407*inter414*inter453*(inter480 + inter497 - 1.0L/2.0L*(-xi + xk)*(-2*zj + 2*zk)));
            hessian.at(3*indexes[0]+1,3*indexes[1]+0) += inter52 - inter75*inter78*k_torsion*pn*(inter109 + inter110 + inter202 + inter350 + inter400 + inter407*inter411*inter428*inter453*inter457 + inter407*inter414*inter453*(inter483 + inter500 - 1.0L/2.0L*(-2*xj + 2*xk)*(-yi + yk))) - inter75*inter80*inter94*inter96*k_torsion*pn;
            hessian.at(3*indexes[0]+1,3*indexes[1]+1) += -inter103*inter75*inter80*inter94*k_torsion*pn + inter22 - inter75*inter78*k_torsion*pn*(inter241 + inter287 + inter338 + inter341 + inter392 + inter407*inter411*inter428*inter448*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(xi - xk)*(-2*xj + 2*xk) - 1.0L/2.0L*(-zi + zk)*(2*zj - 2*zk)));
            hessian.at(3*indexes[0]+1,3*indexes[1]+2) += -inter100*inter75*inter80*inter94*k_torsion*pn + inter3 - inter75*inter78*k_torsion*pn*(inter134 + inter150 + inter155 + inter308 + inter387 + inter407*inter411*inter428*inter438*inter453 + inter407*inter414*inter453*(inter482 + inter488 - 1.0L/2.0L*(yi - yk)*(2*zj - 2*zk)));
            hessian.at(3*indexes[0]+2,3*indexes[1]+0) += -inter104*inter75*inter80*inter96*k_torsion*pn + inter66 - inter75*inter78*k_torsion*pn*(inter170 + inter249 + inter336 + inter367 + inter379 + inter407*inter411*inter453*inter455*inter457 + inter407*inter414*inter453*(inter491 + inter496 - 1.0L/2.0L*(2*xj - 2*xk)*(zi - zk)));
            hessian.at(3*indexes[0]+2,3*indexes[1]+1) += -inter103*inter104*inter75*inter80*k_torsion*pn + inter21 - inter75*inter78*k_torsion*pn*(inter144 + inter163 + inter320 + inter359 + inter373 + inter407*inter411*inter448*inter453*inter455 + inter407*inter414*inter453*(inter479 + inter490 - 1.0L/2.0L*(-2*yj + 2*yk)*(-zi + zk)));
            hessian.at(3*indexes[0]+2,3*indexes[1]+2) += -inter100*inter104*inter75*inter80*k_torsion*pn + inter38 - inter75*inter78*k_torsion*pn*(inter180 + inter240 + inter288 + inter342 + inter370 + inter407*inter411*inter438*inter453*inter455 + inter407*inter414*inter453*(-1.0L/2.0L*(-xi + xk)*(2*xj - 2*xk) - 1.0L/2.0L*(yi - yk)*(-2*yj + 2*yk)));
            hessian.at(3*indexes[0]+0,3*indexes[2]+0) += inter64 - inter75*inter78*k_torsion*pn*(inter164 + inter175 + inter304 + inter332 + inter389 + inter407*inter411*inter417*inter447*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(yi - yj)*(2*yj - 2*yk) - 1.0L/2.0L*(-zi + zj)*(-2*zj + 2*zk))) - inter75*inter80*inter92*inter95*k_torsion*pn;
            hessian.at(3*indexes[0]+0,3*indexes[2]+1) += inter58 - inter75*inter78*k_torsion*pn*(inter132 + inter133 + inter293 + inter299 + inter324 + inter407*inter411*inter417*inter449*inter453 + inter407*inter414*inter453*(inter483 + inter500 - 1.0L/2.0L*(-xi + xj)*(2*yj - 2*yk))) - inter75*inter80*inter82*inter92*k_torsion*pn;
            hessian.at(3*indexes[0]+0,3*indexes[2]+2) += -inter102*inter75*inter80*inter92*k_torsion*pn + inter61 - inter75*inter78*k_torsion*pn*(inter136 + inter228 + inter251 + inter252 + inter377 + inter407*inter411*inter417*inter418*inter453 + inter407*inter414*inter453*(inter491 + inter496 - 1.0L/2.0L*(xi - xj)*(-2*zj + 2*zk)));
            hessian.at(3*indexes[0]+1,3*indexes[2]+0) += inter30 - inter75*inter78*k_torsion*pn*(inter148 + inter192 + inter231 + inter369 + inter391 + inter407*inter411*inter428*inter447*inter453 + inter407*inter414*inter453*(inter495 + inter499 - 1.0L/2.0L*(-2*xj + 2*xk)*(yi - yj))) - inter75*inter80*inter94*inter95*k_torsion*pn;
            hessian.at(3*indexes[0]+1,3*indexes[2]+1) += inter5 - inter75*inter78*k_torsion*pn*(inter118 + inter217 + inter277 + inter366 + inter404 + inter407*inter411*inter428*inter449*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(-xi + xj)*(-2*xj + 2*xk) - 1.0L/2.0L*(zi - zj)*(2*zj - 2*zk))) - inter75*inter80*inter82*inter94*k_torsion*pn;
            hessian.at(3*indexes[0]+1,3*indexes[2]+2) += -inter102*inter75*inter80*inter94*k_torsion*pn + inter33 - inter75*inter78*k_torsion*pn*(inter201 + inter215 + inter272 + inter329 + inter381 + inter407*inter411*inter418*inter428*inter453 + inter407*inter414*inter453*(inter479 + inter490 - 1.0L/2.0L*(-yi + yj)*(2*zj - 2*zk)));
            hessian.at(3*indexes[0]+2,3*indexes[2]+0) += inter10 - inter104*inter75*inter80*inter95*k_torsion*pn - inter75*inter78*k_torsion*pn*(inter207 + inter208 + inter262 + inter298 + inter365 + inter407*inter411*inter447*inter453*inter455 + inter407*inter414*inter453*(inter480 + inter497 - 1.0L/2.0L*(2*xj - 2*xk)*(-zi + zj)));
            hessian.at(3*indexes[0]+2,3*indexes[2]+1) += -inter104*inter75*inter80*inter82*k_torsion*pn + inter37 - inter75*inter78*k_torsion*pn*(inter141 + inter188 + inter195 + inter309 + inter330 + inter407*inter411*inter449*inter453*inter455 + inter407*inter414*inter453*(inter482 + inter488 - 1.0L/2.0L*(-2*yj + 2*yk)*(zi - zj)));
            hessian.at(3*indexes[0]+2,3*indexes[2]+2) += -inter102*inter104*inter75*inter80*k_torsion*pn - inter75*inter78*k_torsion*pn*(inter115 + inter196 + inter258 + inter305 + inter355 + inter407*inter411*inter418*inter453*inter455 + inter407*inter414*inter453*(-1.0L/2.0L*(xi - xj)*(2*xj - 2*xk) - 1.0L/2.0L*(-yi + yj)*(-2*yj + 2*yk))) + inter8;
            hessian.at(3*indexes[0]+0,3*indexes[3]+0) += inter12 + inter51 - inter75*inter80*inter92*inter93*k_torsion*pn;
            hessian.at(3*indexes[0]+0,3*indexes[3]+1) += inter20 + inter74 - inter75*inter80*inter83*inter92*k_torsion*pn;
            hessian.at(3*indexes[0]+0,3*indexes[3]+2) += inter53 + inter67 - inter75*inter80*inter92*inter98*k_torsion*pn;
            hessian.at(3*indexes[0]+1,3*indexes[3]+0) += inter14 + inter32 - inter75*inter80*inter93*inter94*k_torsion*pn;
            hessian.at(3*indexes[0]+1,3*indexes[3]+1) += inter28 - inter75*inter80*inter83*inter94*k_torsion*pn + inter9;
            hessian.at(3*indexes[0]+1,3*indexes[3]+2) += inter57 + inter65 - inter75*inter80*inter94*inter98*k_torsion*pn;
            hessian.at(3*indexes[0]+2,3*indexes[3]+0) += -inter104*inter75*inter80*inter93*k_torsion*pn + inter17 + inter6;
            hessian.at(3*indexes[0]+2,3*indexes[3]+1) += -inter104*inter75*inter80*inter83*k_torsion*pn + inter4 + inter7;
            hessian.at(3*indexes[0]+2,3*indexes[3]+2) += -inter104*inter75*inter80*inter98*k_torsion*pn + inter34 + inter43;
            hessian.at(3*indexes[1]+0,3*indexes[0]+0) += -inter101*inter75*inter80*inter85*k_torsion*pn + inter45 - inter75*inter78*k_torsion*pn*(inter107 + inter113 + inter130 + inter193 + inter340 + inter407*inter411*inter420*inter452*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*yi + 2*yk)*(yj - yk) - 1.0L/2.0L*(2*zi - 2*zk)*(-zj + zk)));
            hessian.at(3*indexes[1]+0,3*indexes[0]+1) += -inter105*inter75*inter80*inter85*k_torsion*pn + inter52 - inter75*inter78*k_torsion*pn*(inter109 + inter110 + inter202 + inter350 + inter400 + inter407*inter411*inter427*inter452*inter453 + inter407*inter414*inter453*(inter483 + inter500 - 1.0L/2.0L*(-xj + xk)*(-2*yi + 2*yk)));
            hessian.at(3*indexes[1]+0,3*indexes[0]+2) += inter66 - inter75*inter78*k_torsion*pn*(inter170 + inter249 + inter336 + inter367 + inter379 + inter407*inter411*inter446*inter452*inter453 + inter407*inter414*inter453*(inter491 + inter496 - 1.0L/2.0L*(xj - xk)*(2*zi - 2*zk))) - inter75*inter80*inter85*inter88*k_torsion*pn;
            hessian.at(3*indexes[1]+1,3*indexes[0]+0) += -inter101*inter75*inter80*inter89*k_torsion*pn + inter47 - inter75*inter78*k_torsion*pn*(inter204 + inter222 + inter271 + inter326 + inter376 + inter407*inter411*inter420*inter453*inter461 + inter407*inter414*inter453*(inter495 + inter499 - 1.0L/2.0L*(2*xi - 2*xk)*(yj - yk)));
            hessian.at(3*indexes[1]+1,3*indexes[0]+1) += -inter105*inter75*inter80*inter89*k_torsion*pn + inter22 - inter75*inter78*k_torsion*pn*(inter241 + inter287 + inter338 + inter341 + inter392 + inter407*inter411*inter427*inter453*inter461 + inter407*inter414*inter453*(-1.0L/2.0L*(2*xi - 2*xk)*(-xj + xk) - 1.0L/2.0L*(-2*zi + 2*zk)*(zj - zk)));
            hessian.at(3*indexes[1]+1,3*indexes[0]+2) += inter21 - inter75*inter78*k_torsion*pn*(inter144 + inter163 + inter320 + inter359 + inter373 + inter407*inter411*inter446*inter453*inter461 + inter407*inter414*inter453*(inter479 + inter490 - 1.0L/2.0L*(-yj + yk)*(-2*zi + 2*zk))) - inter75*inter80*inter88*inter89*k_torsion*pn;
            hessian.at(3*indexes[1]+2,3*indexes[0]+0) += -inter101*inter75*inter80*inter81*k_torsion*pn + inter11 - inter75*inter78*k_torsion*pn*(inter174 + inter225 + inter234 + inter243 + inter319 + inter407*inter411*inter420*inter429*inter453 + inter407*inter414*inter453*(inter480 + inter497 - 1.0L/2.0L*(-2*xi + 2*xk)*(-zj + zk)));
            hessian.at(3*indexes[1]+2,3*indexes[0]+1) += -inter105*inter75*inter80*inter81*k_torsion*pn + inter3 - inter75*inter78*k_torsion*pn*(inter134 + inter150 + inter155 + inter308 + inter387 + inter407*inter411*inter427*inter429*inter453 + inter407*inter414*inter453*(inter482 + inter488 - 1.0L/2.0L*(2*yi - 2*yk)*(zj - zk)));
            hessian.at(3*indexes[1]+2,3*indexes[0]+2) += inter38 - inter75*inter78*k_torsion*pn*(inter180 + inter240 + inter288 + inter342 + inter370 + inter407*inter411*inter429*inter446*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*xi + 2*xk)*(xj - xk) - 1.0L/2.0L*(2*yi - 2*yk)*(-yj + yk))) - inter75*inter80*inter81*inter88*k_torsion*pn;
            hessian.at(3*indexes[1]+0,3*indexes[1]+0) += -inter75*inter78*k_torsion*pn*(2*inter406*inter414*inter419*inter452*inter453 + 2*inter406*inter415*inter419*inter465 + inter406*inter415*inter453*(-1.0L/2.0L*(yk - yl)*(2*yk - 2*yl) - 1.0L/2.0L*(-2*zk + 2*zl)*(-zk + zl)) + inter407*inter411*inter452*inter453*inter457 + 2*inter407*inter414*inter452*inter465 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*yi + 2*yk)*(-yi + yk) - 1.0L/2.0L*(zi - zk)*(2*zi - 2*zk)) + inter407*inter415*(2*(-yi + yk)*(yk - yl) + 2*(zi - zk)*(-zk + zl)) + inter408*inter415*inter419*inter453*inter467) - inter75*inter80*inter85*inter96*k_torsion*pn - inter76*inter79*pow(inter85, 2)*k_torsion*pow(pn, 2);
            hessian.at(3*indexes[1]+0,3*indexes[1]+1) += -inter103*inter75*inter80*inter85*k_torsion*pn + inter40 - inter75*inter78*k_torsion*pn*(inter128 + inter184 + inter187 + inter274 + inter313 + inter318 + inter334 - 1.0L/2.0L*inter406*inter415*inter453*(-xk + xl)*(2*yk - 2*yl) + inter407*inter411*inter448*inter452*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(xi - xk)*(-2*yi + 2*yk) + inter408*inter415*inter419*inter440*inter453);
            hessian.at(3*indexes[1]+0,3*indexes[1]+2) += -inter100*inter75*inter80*inter85*k_torsion*pn + inter24 - inter75*inter78*k_torsion*pn*(inter120 + inter212 + inter213 + inter247 + inter322 + inter343 + inter371 - 1.0L/2.0L*inter406*inter415*inter453*(xk - xl)*(-2*zk + 2*zl) + inter407*inter411*inter438*inter452*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(-xi + xk)*(2*zi - 2*zk) + inter408*inter415*inter419*inter445*inter453);
            hessian.at(3*indexes[1]+1,3*indexes[1]+0) += inter40 - inter75*inter78*k_torsion*pn*(inter128 + inter184 + inter187 + inter274 + inter313 + inter318 + inter334 - 1.0L/2.0L*inter406*inter415*inter453*(-2*xk + 2*xl)*(yk - yl) + inter407*inter411*inter453*inter457*inter461 - 1.0L/2.0L*inter407*inter414*inter453*(2*xi - 2*xk)*(-yi + yk) + inter408*inter415*inter433*inter453*inter467) - inter75*inter80*inter89*inter96*k_torsion*pn;
            hessian.at(3*indexes[1]+1,3*indexes[1]+1) += -inter103*inter75*inter80*inter89*k_torsion*pn - inter75*inter78*k_torsion*pn*(2*inter406*inter414*inter433*inter453*inter461 + 2*inter406*inter415*inter433*inter436 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*xk + 2*xl)*(-xk + xl) - 1.0L/2.0L*(zk - zl)*(2*zk - 2*zl)) + inter407*inter411*inter448*inter453*inter461 + 2*inter407*inter414*inter436*inter461 + inter407*inter414*inter453*(-1.0L/2.0L*(xi - xk)*(2*xi - 2*xk) - 1.0L/2.0L*(-2*zi + 2*zk)*(-zi + zk)) + inter407*inter415*(2*(xi - xk)*(-xk + xl) + 2*(-zi + zk)*(zk - zl)) + inter408*inter415*inter433*inter440*inter453) - inter76*inter79*pow(inter89, 2)*k_torsion*pow(pn, 2);
            hessian.at(3*indexes[1]+1,3*indexes[1]+2) += -inter100*inter75*inter80*inter89*k_torsion*pn + inter69 - inter75*inter78*k_torsion*pn*(inter126 + inter137 + inter166 + inter221 + inter245 + inter284 + inter349 - 1.0L/2.0L*inter406*inter415*inter453*(-yk + yl)*(2*zk - 2*zl) + inter407*inter411*inter438*inter453*inter461 - 1.0L/2.0L*inter407*inter414*inter453*(yi - yk)*(-2*zi + 2*zk) + inter408*inter415*inter433*inter445*inter453);
            hessian.at(3*indexes[1]+2,3*indexes[1]+0) += inter24 - inter75*inter78*k_torsion*pn*(inter120 + inter212 + inter213 + inter247 + inter322 + inter343 + inter371 - 1.0L/2.0L*inter406*inter415*inter453*(2*xk - 2*xl)*(-zk + zl) + inter407*inter411*inter429*inter453*inter457 - 1.0L/2.0L*inter407*inter414*inter453*(-2*xi + 2*xk)*(zi - zk) + inter408*inter415*inter439*inter453*inter467) - inter75*inter80*inter81*inter96*k_torsion*pn;
            hessian.at(3*indexes[1]+2,3*indexes[1]+1) += -inter103*inter75*inter80*inter81*k_torsion*pn + inter69 - inter75*inter78*k_torsion*pn*(inter126 + inter137 + inter166 + inter221 + inter245 + inter284 + inter349 - 1.0L/2.0L*inter406*inter415*inter453*(-2*yk + 2*yl)*(zk - zl) + inter407*inter411*inter429*inter448*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(2*yi - 2*yk)*(-zi + zk) + inter408*inter415*inter439*inter440*inter453);
            hessian.at(3*indexes[1]+2,3*indexes[1]+2) += -inter100*inter75*inter80*inter81*k_torsion*pn - inter75*inter78*k_torsion*pn*(2*inter406*inter414*inter429*inter439*inter453 + 2*inter406*inter415*inter439*inter460 + inter406*inter415*inter453*(-1.0L/2.0L*(xk - xl)*(2*xk - 2*xl) - 1.0L/2.0L*(-2*yk + 2*yl)*(-yk + yl)) + inter407*inter411*inter429*inter438*inter453 + 2*inter407*inter414*inter429*inter460 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*xi + 2*xk)*(-xi + xk) - 1.0L/2.0L*(yi - yk)*(2*yi - 2*yk)) + inter407*inter415*(2*(-xi + xk)*(xk - xl) + 2*(yi - yk)*(-yk + yl)) + inter408*inter415*inter439*inter445*inter453) - inter76*inter79*pow(inter81, 2)*k_torsion*pow(pn, 2);
            hessian.at(3*indexes[1]+0,3*indexes[2]+0) += inter56 - inter75*inter78*k_torsion*pn*(inter154 + inter169 + inter189 + inter191 + inter230 + inter238 + inter310 + inter406*inter415*inter453*(-1.0L/2.0L*(-yj + yl)*(2*yk - 2*yl) - 1.0L/2.0L*(zj - zl)*(-2*zk + 2*zl)) + inter407*inter411*inter447*inter452*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*yi + 2*yk)*(yi - yj) - 1.0L/2.0L*(-zi + zj)*(2*zi - 2*zk)) + inter408*inter415*inter419*inter453*inter463) - inter75*inter80*inter85*inter95*k_torsion*pn;
            hessian.at(3*indexes[1]+0,3*indexes[2]+1) += inter63 - inter75*inter78*k_torsion*pn*(inter124 + inter261 + inter263 + inter300 + inter301 + inter323 + inter382 + inter406*inter415*inter453*(inter493 + inter494 - 1.0L/2.0L*(xj - xl)*(2*yk - 2*yl)) + inter407*inter411*inter449*inter452*inter453 + inter407*inter414*inter453*(inter495 + inter499 - 1.0L/2.0L*(-xi + xj)*(-2*yi + 2*yk)) + inter408*inter415*inter419*inter453*inter456) - inter75*inter80*inter82*inter85*k_torsion*pn;
            hessian.at(3*indexes[1]+0,3*indexes[2]+2) += -inter102*inter75*inter80*inter85*k_torsion*pn + inter42 - inter75*inter78*k_torsion*pn*(inter135 + inter198 + inter282 + inter348 + inter361 + inter390 + inter395 + inter406*inter415*inter453*(inter485 + inter486 - 1.0L/2.0L*(-xj + xl)*(-2*zk + 2*zl)) + inter407*inter411*inter418*inter452*inter453 + inter407*inter414*inter453*(inter480 + inter497 - 1.0L/2.0L*(xi - xj)*(2*zi - 2*zk)) + inter408*inter415*inter419*inter450*inter453);
            hessian.at(3*indexes[1]+1,3*indexes[2]+0) += inter55 - inter75*inter78*k_torsion*pn*(inter125 + inter151 + inter177 + inter209 + inter236 + inter273 + inter352 + inter406*inter415*inter453*(inter478 + inter484 - 1.0L/2.0L*(-2*xk + 2*xl)*(-yj + yl)) + inter407*inter411*inter447*inter453*inter461 + inter407*inter414*inter453*(inter483 + inter500 - 1.0L/2.0L*(2*xi - 2*xk)*(yi - yj)) + inter408*inter415*inter433*inter453*inter463) - inter75*inter80*inter89*inter95*k_torsion*pn;
            hessian.at(3*indexes[1]+1,3*indexes[2]+1) += inter70 - inter75*inter78*k_torsion*pn*(inter157 + inter219 + inter259 + inter270 + inter316 + inter331 + inter363 + inter406*inter415*inter453*(-1.0L/2.0L*(xj - xl)*(-2*xk + 2*xl) - 1.0L/2.0L*(-zj + zl)*(2*zk - 2*zl)) + inter407*inter411*inter449*inter453*inter461 + inter407*inter414*inter453*(-1.0L/2.0L*(-xi + xj)*(2*xi - 2*xk) - 1.0L/2.0L*(-2*zi + 2*zk)*(zi - zj)) + inter408*inter415*inter433*inter453*inter456) - inter75*inter80*inter82*inter89*k_torsion*pn;
            hessian.at(3*indexes[1]+1,3*indexes[2]+2) += -inter102*inter75*inter80*inter89*k_torsion*pn + inter16 - inter75*inter78*k_torsion*pn*(inter161 + inter168 + inter235 + inter250 + inter286 + inter345 + inter347 + inter406*inter415*inter453*(inter481 + inter487 - 1.0L/2.0L*(yj - yl)*(2*zk - 2*zl)) + inter407*inter411*inter418*inter453*inter461 + inter407*inter414*inter453*(inter482 + inter488 - 1.0L/2.0L*(-yi + yj)*(-2*zi + 2*zk)) + inter408*inter415*inter433*inter450*inter453);
            hessian.at(3*indexes[1]+2,3*indexes[2]+0) += inter27 - inter75*inter78*k_torsion*pn*(inter178 + inter182 + inter220 + inter232 + inter246 + inter260 + inter285 + inter406*inter415*inter453*(inter477 + inter492 - 1.0L/2.0L*(2*xk - 2*xl)*(zj - zl)) + inter407*inter411*inter429*inter447*inter453 + inter407*inter414*inter453*(inter491 + inter496 - 1.0L/2.0L*(-2*xi + 2*xk)*(-zi + zj)) + inter408*inter415*inter439*inter453*inter463) - inter75*inter80*inter81*inter95*k_torsion*pn;
            hessian.at(3*indexes[1]+2,3*indexes[2]+1) += inter71 - inter75*inter78*k_torsion*pn*(inter158 + inter179 + inter268 + inter275 + inter280 + inter339 + inter364 + inter406*inter415*inter453*(inter489 + inter498 - 1.0L/2.0L*(-2*yk + 2*yl)*(-zj + zl)) + inter407*inter411*inter429*inter449*inter453 + inter407*inter414*inter453*(inter479 + inter490 - 1.0L/2.0L*(2*yi - 2*yk)*(zi - zj)) + inter408*inter415*inter439*inter453*inter456) - inter75*inter80*inter81*inter82*k_torsion*pn;
            hessian.at(3*indexes[1]+2,3*indexes[2]+2) += -inter102*inter75*inter80*inter81*k_torsion*pn + inter36 - inter75*inter78*k_torsion*pn*(inter142 + inter171 + inter173 + inter227 + inter290 + inter335 + inter401 + inter406*inter415*inter453*(-1.0L/2.0L*(-xj + xl)*(2*xk - 2*xl) - 1.0L/2.0L*(yj - yl)*(-2*yk + 2*yl)) + inter407*inter411*inter418*inter429*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*xi + 2*xk)*(xi - xj) - 1.0L/2.0L*(-yi + yj)*(2*yi - 2*yk)) + inter408*inter415*inter439*inter450*inter453);
            hessian.at(3*indexes[1]+0,3*indexes[3]+0) += inter46 - inter75*inter78*k_torsion*pn*(inter143 + inter156 + inter283 + inter291 + inter297 + inter406*inter415*inter453*(-1.0L/2.0L*(yj - yk)*(2*yk - 2*yl) - 1.0L/2.0L*(-zj + zk)*(-2*zk + 2*zl)) + inter408*inter415*inter419*inter442*inter453) - inter75*inter80*inter85*inter93*k_torsion*pn;
            hessian.at(3*indexes[1]+0,3*indexes[3]+1) += inter59 - inter75*inter78*k_torsion*pn*(inter266 + inter279 + inter383 + inter385 + inter397 + inter406*inter415*inter453*(inter478 + inter484 - 1.0L/2.0L*(-xj + xk)*(2*yk - 2*yl)) + inter408*inter415*inter419*inter443*inter453) - inter75*inter80*inter83*inter85*k_torsion*pn;
            hessian.at(3*indexes[1]+0,3*indexes[3]+2) += inter39 - inter75*inter78*k_torsion*pn*(inter186 + inter223 + inter337 + inter362 + inter384 + inter406*inter415*inter453*(inter477 + inter492 - 1.0L/2.0L*(xj - xk)*(-2*zk + 2*zl)) + inter408*inter415*inter419*inter453*inter464) - inter75*inter80*inter85*inter98*k_torsion*pn;
            hessian.at(3*indexes[1]+1,3*indexes[3]+0) += inter31 - inter75*inter78*k_torsion*pn*(inter106 + inter117 + inter129 + inter160 + inter278 + inter406*inter415*inter453*(inter493 + inter494 - 1.0L/2.0L*(-2*xk + 2*xl)*(yj - yk)) + inter408*inter415*inter433*inter442*inter453) - inter75*inter80*inter89*inter93*k_torsion*pn;
            hessian.at(3*indexes[1]+1,3*indexes[3]+1) += inter26 - inter75*inter78*k_torsion*pn*(inter139 + inter281 + inter295 + inter325 + inter344 + inter406*inter415*inter453*(-1.0L/2.0L*(-xj + xk)*(-2*xk + 2*xl) - 1.0L/2.0L*(zj - zk)*(2*zk - 2*zl)) + inter408*inter415*inter433*inter443*inter453) - inter75*inter80*inter83*inter89*k_torsion*pn;
            hessian.at(3*indexes[1]+1,3*indexes[3]+2) += inter62 - inter75*inter78*k_torsion*pn*(inter172 + inter239 + inter244 + inter314 + inter402 + inter406*inter415*inter453*(inter489 + inter498 - 1.0L/2.0L*(-yj + yk)*(2*zk - 2*zl)) + inter408*inter415*inter433*inter453*inter464) - inter75*inter80*inter89*inter98*k_torsion*pn;
            hessian.at(3*indexes[1]+2,3*indexes[3]+0) += inter13 - inter75*inter78*k_torsion*pn*(inter127 + inter149 + inter216 + inter327 + inter346 + inter406*inter415*inter453*(inter485 + inter486 - 1.0L/2.0L*(2*xk - 2*xl)*(-zj + zk)) + inter408*inter415*inter439*inter442*inter453) - inter75*inter80*inter81*inter93*k_torsion*pn;
            hessian.at(3*indexes[1]+2,3*indexes[3]+1) += inter44 - inter75*inter78*k_torsion*pn*(inter112 + inter121 + inter205 + inter248 + inter351 + inter406*inter415*inter453*(inter481 + inter487 - 1.0L/2.0L*(-2*yk + 2*yl)*(zj - zk)) + inter408*inter415*inter439*inter443*inter453) - inter75*inter80*inter81*inter83*k_torsion*pn;
            hessian.at(3*indexes[1]+2,3*indexes[3]+2) += inter68 - inter75*inter78*k_torsion*pn*(inter255 + inter256 + inter276 + inter374 + inter378 + inter406*inter415*inter453*(-1.0L/2.0L*(xj - xk)*(2*xk - 2*xl) - 1.0L/2.0L*(-yj + yk)*(-2*yk + 2*yl)) + inter408*inter415*inter439*inter453*inter464) - inter75*inter80*inter81*inter98*k_torsion*pn;
            hessian.at(3*indexes[2]+0,3*indexes[0]+0) += -inter101*inter75*inter80*inter87*k_torsion*pn + inter64 - inter75*inter78*k_torsion*pn*(inter164 + inter175 + inter304 + inter332 + inter389 + inter407*inter411*inter420*inter453*inter459 + inter407*inter414*inter453*(-1.0L/2.0L*(2*yi - 2*yj)*(yj - yk) - 1.0L/2.0L*(-2*zi + 2*zj)*(-zj + zk)));
            hessian.at(3*indexes[2]+0,3*indexes[0]+1) += -inter105*inter75*inter80*inter87*k_torsion*pn + inter30 - inter75*inter78*k_torsion*pn*(inter148 + inter192 + inter231 + inter369 + inter391 + inter407*inter411*inter427*inter453*inter459 + inter407*inter414*inter453*(inter495 + inter499 - 1.0L/2.0L*(-xj + xk)*(2*yi - 2*yj)));
            hessian.at(3*indexes[2]+0,3*indexes[0]+2) += inter10 - inter75*inter78*k_torsion*pn*(inter207 + inter208 + inter262 + inter298 + inter365 + inter407*inter411*inter446*inter453*inter459 + inter407*inter414*inter453*(inter480 + inter497 - 1.0L/2.0L*(xj - xk)*(-2*zi + 2*zj))) - inter75*inter80*inter87*inter88*k_torsion*pn;
            hessian.at(3*indexes[2]+1,3*indexes[0]+0) += -inter101*inter75*inter80*inter86*k_torsion*pn + inter58 - inter75*inter78*k_torsion*pn*(inter132 + inter133 + inter293 + inter299 + inter324 + inter407*inter411*inter420*inter422*inter453 + inter407*inter414*inter453*(inter483 + inter500 - 1.0L/2.0L*(-2*xi + 2*xj)*(yj - yk)));
            hessian.at(3*indexes[2]+1,3*indexes[0]+1) += -inter105*inter75*inter80*inter86*k_torsion*pn + inter5 - inter75*inter78*k_torsion*pn*(inter118 + inter217 + inter277 + inter366 + inter404 + inter407*inter411*inter422*inter427*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*xi + 2*xj)*(-xj + xk) - 1.0L/2.0L*(2*zi - 2*zj)*(zj - zk)));
            hessian.at(3*indexes[2]+1,3*indexes[0]+2) += inter37 - inter75*inter78*k_torsion*pn*(inter141 + inter188 + inter195 + inter309 + inter330 + inter407*inter411*inter422*inter446*inter453 + inter407*inter414*inter453*(inter482 + inter488 - 1.0L/2.0L*(-yj + yk)*(2*zi - 2*zj))) - inter75*inter80*inter86*inter88*k_torsion*pn;
            hessian.at(3*indexes[2]+2,3*indexes[0]+0) += -inter101*inter75*inter80*inter84*k_torsion*pn + inter61 - inter75*inter78*k_torsion*pn*(inter136 + inter228 + inter251 + inter252 + inter377 + inter407*inter411*inter420*inter451*inter453 + inter407*inter414*inter453*(inter491 + inter496 - 1.0L/2.0L*(2*xi - 2*xj)*(-zj + zk)));
            hessian.at(3*indexes[2]+2,3*indexes[0]+1) += -inter105*inter75*inter80*inter84*k_torsion*pn + inter33 - inter75*inter78*k_torsion*pn*(inter201 + inter215 + inter272 + inter329 + inter381 + inter407*inter411*inter427*inter451*inter453 + inter407*inter414*inter453*(inter479 + inter490 - 1.0L/2.0L*(-2*yi + 2*yj)*(zj - zk)));
            hessian.at(3*indexes[2]+2,3*indexes[0]+2) += -inter75*inter78*k_torsion*pn*(inter115 + inter196 + inter258 + inter305 + inter355 + inter407*inter411*inter446*inter451*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(2*xi - 2*xj)*(xj - xk) - 1.0L/2.0L*(-2*yi + 2*yj)*(-yj + yk))) - inter75*inter80*inter84*inter88*k_torsion*pn + inter8;
            hessian.at(3*indexes[2]+0,3*indexes[1]+0) += inter56 - inter75*inter78*k_torsion*pn*(inter154 + inter169 + inter189 + inter191 + inter230 + inter238 + inter310 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*yj + 2*yl)*(yk - yl) - 1.0L/2.0L*(2*zj - 2*zl)*(-zk + zl)) + inter407*inter411*inter453*inter457*inter459 + inter407*inter414*inter453*(-1.0L/2.0L*(-yi + yk)*(2*yi - 2*yj) - 1.0L/2.0L*(-2*zi + 2*zj)*(zi - zk)) + inter408*inter415*inter432*inter453*inter467) - inter75*inter80*inter87*inter96*k_torsion*pn;
            hessian.at(3*indexes[2]+0,3*indexes[1]+1) += -inter103*inter75*inter80*inter87*k_torsion*pn + inter55 - inter75*inter78*k_torsion*pn*(inter125 + inter151 + inter177 + inter209 + inter236 + inter273 + inter352 + inter406*inter415*inter453*(inter478 + inter484 - 1.0L/2.0L*(-xk + xl)*(-2*yj + 2*yl)) + inter407*inter411*inter448*inter453*inter459 + inter407*inter414*inter453*(inter483 + inter500 - 1.0L/2.0L*(xi - xk)*(2*yi - 2*yj)) + inter408*inter415*inter432*inter440*inter453);
            hessian.at(3*indexes[2]+0,3*indexes[1]+2) += -inter100*inter75*inter80*inter87*k_torsion*pn + inter27 - inter75*inter78*k_torsion*pn*(inter178 + inter182 + inter220 + inter232 + inter246 + inter260 + inter285 + inter406*inter415*inter453*(inter477 + inter492 - 1.0L/2.0L*(xk - xl)*(2*zj - 2*zl)) + inter407*inter411*inter438*inter453*inter459 + inter407*inter414*inter453*(inter491 + inter496 - 1.0L/2.0L*(-xi + xk)*(-2*zi + 2*zj)) + inter408*inter415*inter432*inter445*inter453);
            hessian.at(3*indexes[2]+1,3*indexes[1]+0) += inter63 - inter75*inter78*k_torsion*pn*(inter124 + inter261 + inter263 + inter300 + inter301 + inter323 + inter382 + inter406*inter415*inter453*(inter493 + inter494 - 1.0L/2.0L*(2*xj - 2*xl)*(yk - yl)) + inter407*inter411*inter422*inter453*inter457 + inter407*inter414*inter453*(inter495 + inter499 - 1.0L/2.0L*(-2*xi + 2*xj)*(-yi + yk)) + inter408*inter415*inter444*inter453*inter467) - inter75*inter80*inter86*inter96*k_torsion*pn;
            hessian.at(3*indexes[2]+1,3*indexes[1]+1) += -inter103*inter75*inter80*inter86*k_torsion*pn + inter70 - inter75*inter78*k_torsion*pn*(inter157 + inter219 + inter259 + inter270 + inter316 + inter331 + inter363 + inter406*inter415*inter453*(-1.0L/2.0L*(2*xj - 2*xl)*(-xk + xl) - 1.0L/2.0L*(-2*zj + 2*zl)*(zk - zl)) + inter407*inter411*inter422*inter448*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*xi + 2*xj)*(xi - xk) - 1.0L/2.0L*(-zi + zk)*(2*zi - 2*zj)) + inter408*inter415*inter440*inter444*inter453);
            hessian.at(3*indexes[2]+1,3*indexes[1]+2) += -inter100*inter75*inter80*inter86*k_torsion*pn + inter71 - inter75*inter78*k_torsion*pn*(inter158 + inter179 + inter268 + inter275 + inter280 + inter339 + inter364 + inter406*inter415*inter453*(inter489 + inter498 - 1.0L/2.0L*(-yk + yl)*(-2*zj + 2*zl)) + inter407*inter411*inter422*inter438*inter453 + inter407*inter414*inter453*(inter479 + inter490 - 1.0L/2.0L*(yi - yk)*(2*zi - 2*zj)) + inter408*inter415*inter444*inter445*inter453);
            hessian.at(3*indexes[2]+2,3*indexes[1]+0) += inter42 - inter75*inter78*k_torsion*pn*(inter135 + inter198 + inter282 + inter348 + inter361 + inter390 + inter395 + inter406*inter415*inter453*(inter485 + inter486 - 1.0L/2.0L*(-2*xj + 2*xl)*(-zk + zl)) + inter407*inter411*inter451*inter453*inter457 + inter407*inter414*inter453*(inter480 + inter497 - 1.0L/2.0L*(2*xi - 2*xj)*(zi - zk)) + inter408*inter415*inter453*inter466*inter467) - inter75*inter80*inter84*inter96*k_torsion*pn;
            hessian.at(3*indexes[2]+2,3*indexes[1]+1) += -inter103*inter75*inter80*inter84*k_torsion*pn + inter16 - inter75*inter78*k_torsion*pn*(inter161 + inter168 + inter235 + inter250 + inter286 + inter345 + inter347 + inter406*inter415*inter453*(inter481 + inter487 - 1.0L/2.0L*(2*yj - 2*yl)*(zk - zl)) + inter407*inter411*inter448*inter451*inter453 + inter407*inter414*inter453*(inter482 + inter488 - 1.0L/2.0L*(-2*yi + 2*yj)*(-zi + zk)) + inter408*inter415*inter440*inter453*inter466);
            hessian.at(3*indexes[2]+2,3*indexes[1]+2) += -inter100*inter75*inter80*inter84*k_torsion*pn + inter36 - inter75*inter78*k_torsion*pn*(inter142 + inter171 + inter173 + inter227 + inter290 + inter335 + inter401 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*xj + 2*xl)*(xk - xl) - 1.0L/2.0L*(2*yj - 2*yl)*(-yk + yl)) + inter407*inter411*inter438*inter451*inter453 + inter407*inter414*inter453*(-1.0L/2.0L*(-xi + xk)*(2*xi - 2*xj) - 1.0L/2.0L*(-2*yi + 2*yj)*(yi - yk)) + inter408*inter415*inter445*inter453*inter466);
            hessian.at(3*indexes[2]+0,3*indexes[2]+0) += -inter75*inter78*k_torsion*pn*(2*inter406*inter414*inter432*inter453*inter459 + 2*inter406*inter415*inter432*inter458 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*yj + 2*yl)*(-yj + yl) - 1.0L/2.0L*(zj - zl)*(2*zj - 2*zl)) + inter407*inter411*inter447*inter453*inter459 + inter407*inter414*inter453*(-1.0L/2.0L*(yi - yj)*(2*yi - 2*yj) - 1.0L/2.0L*(-2*zi + 2*zj)*(-zi + zj)) + 2*inter407*inter414*inter458*inter459 + inter407*inter415*(2*(yi - yj)*(-yj + yl) + 2*(-zi + zj)*(zj - zl)) + inter408*inter415*inter432*inter453*inter463) - inter75*inter80*inter87*inter95*k_torsion*pn - inter76*inter79*pow(inter87, 2)*k_torsion*pow(pn, 2);
            hessian.at(3*indexes[2]+0,3*indexes[2]+1) += inter49 - inter75*inter78*k_torsion*pn*(inter108 + inter114 + inter116 + inter183 + inter185 + inter237 + inter393 - 1.0L/2.0L*inter406*inter415*inter453*(xj - xl)*(-2*yj + 2*yl) + inter407*inter411*inter449*inter453*inter459 - 1.0L/2.0L*inter407*inter414*inter453*(-xi + xj)*(2*yi - 2*yj) + inter408*inter415*inter432*inter453*inter456) - inter75*inter80*inter82*inter87*k_torsion*pn;
            hessian.at(3*indexes[2]+0,3*indexes[2]+2) += inter0 - inter102*inter75*inter80*inter87*k_torsion*pn - inter75*inter78*k_torsion*pn*(inter152 + inter203 + inter233 + inter257 + inter356 + inter380 + inter403 - 1.0L/2.0L*inter406*inter415*inter453*(-xj + xl)*(2*zj - 2*zl) + inter407*inter411*inter418*inter453*inter459 - 1.0L/2.0L*inter407*inter414*inter453*(xi - xj)*(-2*zi + 2*zj) + inter408*inter415*inter432*inter450*inter453);
            hessian.at(3*indexes[2]+1,3*indexes[2]+0) += inter49 - inter75*inter78*k_torsion*pn*(inter108 + inter114 + inter116 + inter183 + inter185 + inter237 + inter393 - 1.0L/2.0L*inter406*inter415*inter453*(2*xj - 2*xl)*(-yj + yl) + inter407*inter411*inter422*inter447*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(-2*xi + 2*xj)*(yi - yj) + inter408*inter415*inter444*inter453*inter463) - inter75*inter80*inter86*inter95*k_torsion*pn;
            hessian.at(3*indexes[2]+1,3*indexes[2]+1) += -inter75*inter78*k_torsion*pn*(2*inter406*inter414*inter422*inter444*inter453 + 2*inter406*inter415*inter437*inter444 + inter406*inter415*inter453*(-1.0L/2.0L*(xj - xl)*(2*xj - 2*xl) - 1.0L/2.0L*(-2*zj + 2*zl)*(-zj + zl)) + inter407*inter411*inter422*inter449*inter453 + 2*inter407*inter414*inter422*inter437 + inter407*inter414*inter453*(-1.0L/2.0L*(-2*xi + 2*xj)*(-xi + xj) - 1.0L/2.0L*(zi - zj)*(2*zi - 2*zj)) + inter407*inter415*(2*(-xi + xj)*(xj - xl) + 2*(zi - zj)*(-zj + zl)) + inter408*inter415*inter444*inter453*inter456) - inter75*inter80*inter82*inter86*k_torsion*pn - inter76*inter79*pow(inter86, 2)*k_torsion*pow(pn, 2);
            hessian.at(3*indexes[2]+1,3*indexes[2]+2) += -inter102*inter75*inter80*inter86*k_torsion*pn + inter35 - inter75*inter78*k_torsion*pn*(inter119 + inter138 + inter145 + inter190 + inter242 + inter292 + inter354 - 1.0L/2.0L*inter406*inter415*inter453*(yj - yl)*(-2*zj + 2*zl) + inter407*inter411*inter418*inter422*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(-yi + yj)*(2*zi - 2*zj) + inter408*inter415*inter444*inter450*inter453);
            hessian.at(3*indexes[2]+2,3*indexes[2]+0) += inter0 - inter75*inter78*k_torsion*pn*(inter152 + inter203 + inter233 + inter257 + inter356 + inter380 + inter403 - 1.0L/2.0L*inter406*inter415*inter453*(-2*xj + 2*xl)*(zj - zl) + inter407*inter411*inter447*inter451*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(2*xi - 2*xj)*(-zi + zj) + inter408*inter415*inter453*inter463*inter466) - inter75*inter80*inter84*inter95*k_torsion*pn;
            hessian.at(3*indexes[2]+2,3*indexes[2]+1) += inter35 - inter75*inter78*k_torsion*pn*(inter119 + inter138 + inter145 + inter190 + inter242 + inter292 + inter354 - 1.0L/2.0L*inter406*inter415*inter453*(2*yj - 2*yl)*(-zj + zl) + inter407*inter411*inter449*inter451*inter453 - 1.0L/2.0L*inter407*inter414*inter453*(-2*yi + 2*yj)*(zi - zj) + inter408*inter415*inter453*inter456*inter466) - inter75*inter80*inter82*inter84*k_torsion*pn;
            hessian.at(3*indexes[2]+2,3*indexes[2]+2) += -inter102*inter75*inter80*inter84*k_torsion*pn - inter75*inter78*k_torsion*pn*(2*inter406*inter414*inter451*inter453*inter466 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*xj + 2*xl)*(-xj + xl) - 1.0L/2.0L*(yj - yl)*(2*yj - 2*yl)) + 2*inter406*inter415*inter462*inter466 + inter407*inter411*inter418*inter451*inter453 + 2*inter407*inter414*inter451*inter462 + inter407*inter414*inter453*(-1.0L/2.0L*(xi - xj)*(2*xi - 2*xj) - 1.0L/2.0L*(-2*yi + 2*yj)*(-yi + yj)) + inter407*inter415*(2*(xi - xj)*(-xj + xl) + 2*(-yi + yj)*(yj - yl)) + inter408*inter415*inter450*inter453*inter466) - inter76*inter79*pow(inter84, 2)*k_torsion*pow(pn, 2);
            hessian.at(3*indexes[2]+0,3*indexes[3]+0) += inter41 - inter75*inter78*k_torsion*pn*(inter123 + inter167 + inter303 + inter368 + inter394 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*yj + 2*yl)*(yj - yk) - 1.0L/2.0L*(-zj + zk)*(2*zj - 2*zl)) + inter408*inter415*inter432*inter442*inter453) - inter75*inter80*inter87*inter93*k_torsion*pn;
            hessian.at(3*indexes[2]+0,3*indexes[3]+1) += inter48 - inter75*inter78*k_torsion*pn*(inter111 + inter140 + inter269 + inter357 + inter396 + inter406*inter415*inter453*(inter493 + inter494 - 1.0L/2.0L*(-xj + xk)*(-2*yj + 2*yl)) + inter408*inter415*inter432*inter443*inter453) - inter75*inter80*inter83*inter87*k_torsion*pn;
            hessian.at(3*indexes[2]+0,3*indexes[3]+2) += inter15 - inter75*inter78*k_torsion*pn*(inter181 + inter211 + inter254 + inter328 + inter333 + inter406*inter415*inter453*(inter485 + inter486 - 1.0L/2.0L*(xj - xk)*(2*zj - 2*zl)) + inter408*inter415*inter432*inter453*inter464) - inter75*inter80*inter87*inter98*k_torsion*pn;
            hessian.at(3*indexes[2]+1,3*indexes[3]+0) += inter72 - inter75*inter78*k_torsion*pn*(inter176 + inter194 + inter200 + inter210 + inter294 + inter406*inter415*inter453*(inter478 + inter484 - 1.0L/2.0L*(2*xj - 2*xl)*(yj - yk)) + inter408*inter415*inter442*inter444*inter453) - inter75*inter80*inter86*inter93*k_torsion*pn;
            hessian.at(3*indexes[2]+1,3*indexes[3]+1) += inter1 - inter75*inter78*k_torsion*pn*(inter162 + inter197 + inter214 + inter317 + inter372 + inter406*inter415*inter453*(-1.0L/2.0L*(-xj + xk)*(2*xj - 2*xl) - 1.0L/2.0L*(-2*zj + 2*zl)*(zj - zk)) + inter408*inter415*inter443*inter444*inter453) - inter75*inter80*inter83*inter86*k_torsion*pn;
            hessian.at(3*indexes[2]+1,3*indexes[3]+2) += inter54 - inter75*inter78*k_torsion*pn*(inter153 + inter229 + inter267 + inter289 + inter398 + inter406*inter415*inter453*(inter481 + inter487 - 1.0L/2.0L*(-yj + yk)*(-2*zj + 2*zl)) + inter408*inter415*inter444*inter453*inter464) - inter75*inter80*inter86*inter98*k_torsion*pn;
            hessian.at(3*indexes[2]+2,3*indexes[3]+0) += inter23 - inter75*inter78*k_torsion*pn*(inter131 + inter264 + inter296 + inter302 + inter307 + inter406*inter415*inter453*(inter477 + inter492 - 1.0L/2.0L*(-2*xj + 2*xl)*(-zj + zk)) + inter408*inter415*inter442*inter453*inter466) - inter75*inter80*inter84*inter93*k_torsion*pn;
            hessian.at(3*indexes[2]+2,3*indexes[3]+1) += inter29 - inter75*inter78*k_torsion*pn*(inter159 + inter165 + inter311 + inter312 + inter386 + inter406*inter415*inter453*(inter489 + inter498 - 1.0L/2.0L*(2*yj - 2*yl)*(zj - zk)) + inter408*inter415*inter443*inter453*inter466) - inter75*inter80*inter83*inter84*k_torsion*pn;
            hessian.at(3*indexes[2]+2,3*indexes[3]+2) += inter18 - inter75*inter78*k_torsion*pn*(inter147 + inter226 + inter358 + inter360 + inter388 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*xj + 2*xl)*(xj - xk) - 1.0L/2.0L*(-yj + yk)*(2*yj - 2*yl)) + inter408*inter415*inter453*inter464*inter466) - inter75*inter80*inter84*inter98*k_torsion*pn;
            hessian.at(3*indexes[3]+0,3*indexes[0]+0) += -inter101*inter75*inter80*inter99*k_torsion*pn + inter12 + inter51;
            hessian.at(3*indexes[3]+0,3*indexes[0]+1) += -inter105*inter75*inter80*inter99*k_torsion*pn + inter14 + inter32;
            hessian.at(3*indexes[3]+0,3*indexes[0]+2) += inter17 + inter6 - inter75*inter80*inter88*inter99*k_torsion*pn;
            hessian.at(3*indexes[3]+1,3*indexes[0]+0) += -inter101*inter75*inter80*inter97*k_torsion*pn + inter20 + inter74;
            hessian.at(3*indexes[3]+1,3*indexes[0]+1) += -inter105*inter75*inter80*inter97*k_torsion*pn + inter28 + inter9;
            hessian.at(3*indexes[3]+1,3*indexes[0]+2) += inter4 + inter7 - inter75*inter80*inter88*inter97*k_torsion*pn;
            hessian.at(3*indexes[3]+2,3*indexes[0]+0) += -inter101*inter75*inter80*inter91*k_torsion*pn + inter53 + inter67;
            hessian.at(3*indexes[3]+2,3*indexes[0]+1) += -inter105*inter75*inter80*inter91*k_torsion*pn + inter57 + inter65;
            hessian.at(3*indexes[3]+2,3*indexes[0]+2) += inter34 + inter43 - inter75*inter80*inter88*inter91*k_torsion*pn;
            hessian.at(3*indexes[3]+0,3*indexes[1]+0) += inter46 - inter75*inter78*k_torsion*pn*(inter143 + inter156 + inter283 + inter291 + inter297 + inter406*inter415*inter453*(-1.0L/2.0L*(2*yj - 2*yk)*(yk - yl) - 1.0L/2.0L*(-2*zj + 2*zk)*(-zk + zl)) + inter408*inter415*inter435*inter453*inter467) - inter75*inter80*inter96*inter99*k_torsion*pn;
            hessian.at(3*indexes[3]+0,3*indexes[1]+1) += -inter103*inter75*inter80*inter99*k_torsion*pn + inter31 - inter75*inter78*k_torsion*pn*(inter106 + inter117 + inter129 + inter160 + inter278 + inter406*inter415*inter453*(inter493 + inter494 - 1.0L/2.0L*(-xk + xl)*(2*yj - 2*yk)) + inter408*inter415*inter435*inter440*inter453);
            hessian.at(3*indexes[3]+0,3*indexes[1]+2) += -inter100*inter75*inter80*inter99*k_torsion*pn + inter13 - inter75*inter78*k_torsion*pn*(inter127 + inter149 + inter216 + inter327 + inter346 + inter406*inter415*inter453*(inter485 + inter486 - 1.0L/2.0L*(xk - xl)*(-2*zj + 2*zk)) + inter408*inter415*inter435*inter445*inter453);
            hessian.at(3*indexes[3]+1,3*indexes[1]+0) += inter59 - inter75*inter78*k_torsion*pn*(inter266 + inter279 + inter383 + inter385 + inter397 + inter406*inter415*inter453*(inter478 + inter484 - 1.0L/2.0L*(-2*xj + 2*xk)*(yk - yl)) + inter408*inter415*inter425*inter453*inter467) - inter75*inter80*inter96*inter97*k_torsion*pn;
            hessian.at(3*indexes[3]+1,3*indexes[1]+1) += -inter103*inter75*inter80*inter97*k_torsion*pn + inter26 - inter75*inter78*k_torsion*pn*(inter139 + inter281 + inter295 + inter325 + inter344 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*xj + 2*xk)*(-xk + xl) - 1.0L/2.0L*(2*zj - 2*zk)*(zk - zl)) + inter408*inter415*inter425*inter440*inter453);
            hessian.at(3*indexes[3]+1,3*indexes[1]+2) += -inter100*inter75*inter80*inter97*k_torsion*pn + inter44 - inter75*inter78*k_torsion*pn*(inter112 + inter121 + inter205 + inter248 + inter351 + inter406*inter415*inter453*(inter481 + inter487 - 1.0L/2.0L*(-yk + yl)*(2*zj - 2*zk)) + inter408*inter415*inter425*inter445*inter453);
            hessian.at(3*indexes[3]+2,3*indexes[1]+0) += inter39 - inter75*inter78*k_torsion*pn*(inter186 + inter223 + inter337 + inter362 + inter384 + inter406*inter415*inter453*(inter477 + inter492 - 1.0L/2.0L*(2*xj - 2*xk)*(-zk + zl)) + inter408*inter415*inter441*inter453*inter467) - inter75*inter80*inter91*inter96*k_torsion*pn;
            hessian.at(3*indexes[3]+2,3*indexes[1]+1) += -inter103*inter75*inter80*inter91*k_torsion*pn + inter62 - inter75*inter78*k_torsion*pn*(inter172 + inter239 + inter244 + inter314 + inter402 + inter406*inter415*inter453*(inter489 + inter498 - 1.0L/2.0L*(-2*yj + 2*yk)*(zk - zl)) + inter408*inter415*inter440*inter441*inter453);
            hessian.at(3*indexes[3]+2,3*indexes[1]+2) += -inter100*inter75*inter80*inter91*k_torsion*pn + inter68 - inter75*inter78*k_torsion*pn*(inter255 + inter256 + inter276 + inter374 + inter378 + inter406*inter415*inter453*(-1.0L/2.0L*(2*xj - 2*xk)*(xk - xl) - 1.0L/2.0L*(-2*yj + 2*yk)*(-yk + yl)) + inter408*inter415*inter441*inter445*inter453);
            hessian.at(3*indexes[3]+0,3*indexes[2]+0) += inter41 - inter75*inter78*k_torsion*pn*(inter123 + inter167 + inter303 + inter368 + inter394 + inter406*inter415*inter453*(-1.0L/2.0L*(-yj + yl)*(2*yj - 2*yk) - 1.0L/2.0L*(-2*zj + 2*zk)*(zj - zl)) + inter408*inter415*inter435*inter453*inter463) - inter75*inter80*inter95*inter99*k_torsion*pn;
            hessian.at(3*indexes[3]+0,3*indexes[2]+1) += inter72 - inter75*inter78*k_torsion*pn*(inter176 + inter194 + inter200 + inter210 + inter294 + inter406*inter415*inter453*(inter478 + inter484 - 1.0L/2.0L*(xj - xl)*(2*yj - 2*yk)) + inter408*inter415*inter435*inter453*inter456) - inter75*inter80*inter82*inter99*k_torsion*pn;
            hessian.at(3*indexes[3]+0,3*indexes[2]+2) += -inter102*inter75*inter80*inter99*k_torsion*pn + inter23 - inter75*inter78*k_torsion*pn*(inter131 + inter264 + inter296 + inter302 + inter307 + inter406*inter415*inter453*(inter477 + inter492 - 1.0L/2.0L*(-xj + xl)*(-2*zj + 2*zk)) + inter408*inter415*inter435*inter450*inter453);
            hessian.at(3*indexes[3]+1,3*indexes[2]+0) += inter48 - inter75*inter78*k_torsion*pn*(inter111 + inter140 + inter269 + inter357 + inter396 + inter406*inter415*inter453*(inter493 + inter494 - 1.0L/2.0L*(-2*xj + 2*xk)*(-yj + yl)) + inter408*inter415*inter425*inter453*inter463) - inter75*inter80*inter95*inter97*k_torsion*pn;
            hessian.at(3*indexes[3]+1,3*indexes[2]+1) += inter1 - inter75*inter78*k_torsion*pn*(inter162 + inter197 + inter214 + inter317 + inter372 + inter406*inter415*inter453*(-1.0L/2.0L*(-2*xj + 2*xk)*(xj - xl) - 1.0L/2.0L*(-zj + zl)*(2*zj - 2*zk)) + inter408*inter415*inter425*inter453*inter456) - inter75*inter80*inter82*inter97*k_torsion*pn;
            hessian.at(3*indexes[3]+1,3*indexes[2]+2) += -inter102*inter75*inter80*inter97*k_torsion*pn + inter29 - inter75*inter78*k_torsion*pn*(inter159 + inter165 + inter311 + inter312 + inter386 + inter406*inter415*inter453*(inter489 + inter498 - 1.0L/2.0L*(yj - yl)*(2*zj - 2*zk)) + inter408*inter415*inter425*inter450*inter453);
            hessian.at(3*indexes[3]+2,3*indexes[2]+0) += inter15 - inter75*inter78*k_torsion*pn*(inter181 + inter211 + inter254 + inter328 + inter333 + inter406*inter415*inter453*(inter485 + inter486 - 1.0L/2.0L*(2*xj - 2*xk)*(zj - zl)) + inter408*inter415*inter441*inter453*inter463) - inter75*inter80*inter91*inter95*k_torsion*pn;
            hessian.at(3*indexes[3]+2,3*indexes[2]+1) += inter54 - inter75*inter78*k_torsion*pn*(inter153 + inter229 + inter267 + inter289 + inter398 + inter406*inter415*inter453*(inter481 + inter487 - 1.0L/2.0L*(-2*yj + 2*yk)*(-zj + zl)) + inter408*inter415*inter441*inter453*inter456) - inter75*inter80*inter82*inter91*k_torsion*pn;
            hessian.at(3*indexes[3]+2,3*indexes[2]+2) += -inter102*inter75*inter80*inter91*k_torsion*pn + inter18 - inter75*inter78*k_torsion*pn*(inter147 + inter226 + inter358 + inter360 + inter388 + inter406*inter415*inter453*(-1.0L/2.0L*(-xj + xl)*(2*xj - 2*xk) - 1.0L/2.0L*(-2*yj + 2*yk)*(yj - yl)) + inter408*inter415*inter441*inter450*inter453);
            hessian.at(3*indexes[3]+0,3*indexes[3]+0) += -inter75*inter78*k_torsion*pn*(2*inter406*inter415*inter431*inter435 + inter406*inter415*inter453*inter475 + inter408*inter415*inter435*inter442*inter453) - inter75*inter80*inter93*inter99*k_torsion*pn - inter76*inter79*pow(inter99, 2)*k_torsion*pow(pn, 2);
            hessian.at(3*indexes[3]+0,3*indexes[3]+1) += inter19 - inter75*inter78*k_torsion*pn*(inter146 + inter306 - 1.0L/2.0L*inter406*inter415*inter453*(-xj + xk)*(2*yj - 2*yk) + inter408*inter415*inter435*inter443*inter453) - inter75*inter80*inter83*inter99*k_torsion*pn;
            hessian.at(3*indexes[3]+0,3*indexes[3]+2) += inter50 - inter75*inter78*k_torsion*pn*(inter265 + inter321 - 1.0L/2.0L*inter406*inter415*inter453*(xj - xk)*(-2*zj + 2*zk) + inter408*inter415*inter435*inter453*inter464) - inter75*inter80*inter98*inter99*k_torsion*pn;
            hessian.at(3*indexes[3]+1,3*indexes[3]+0) += inter19 - inter75*inter78*k_torsion*pn*(inter146 + inter306 - 1.0L/2.0L*inter406*inter415*inter453*(-2*xj + 2*xk)*(yj - yk) + inter408*inter415*inter425*inter442*inter453) - inter75*inter80*inter93*inter97*k_torsion*pn;
            hessian.at(3*indexes[3]+1,3*indexes[3]+1) += -inter75*inter78*k_torsion*pn*(2*inter406*inter415*inter425*inter430 + inter406*inter415*inter453*inter470 + inter408*inter415*inter425*inter443*inter453) - inter75*inter80*inter83*inter97*k_torsion*pn - inter76*inter79*pow(inter97, 2)*k_torsion*pow(pn, 2);
            hessian.at(3*indexes[3]+1,3*indexes[3]+2) += inter73 - inter75*inter78*k_torsion*pn*(inter253 + inter315 - 1.0L/2.0L*inter406*inter415*inter453*(-yj + yk)*(2*zj - 2*zk) + inter408*inter415*inter425*inter453*inter464) - inter75*inter80*inter97*inter98*k_torsion*pn;
            hessian.at(3*indexes[3]+2,3*indexes[3]+0) += inter50 - inter75*inter78*k_torsion*pn*(inter265 + inter321 - 1.0L/2.0L*inter406*inter415*inter453*(2*xj - 2*xk)*(-zj + zk) + inter408*inter415*inter441*inter442*inter453) - inter75*inter80*inter91*inter93*k_torsion*pn;
            hessian.at(3*indexes[3]+2,3*indexes[3]+1) += inter73 - inter75*inter78*k_torsion*pn*(inter253 + inter315 - 1.0L/2.0L*inter406*inter415*inter453*(-2*yj + 2*yk)*(zj - zk) + inter408*inter415*inter441*inter443*inter453) - inter75*inter80*inter83*inter91*k_torsion*pn;
            hessian.at(3*indexes[3]+2,3*indexes[3]+2) += -inter75*inter78*k_torsion*pn*(2*inter406*inter415*inter421*inter441 + inter406*inter415*inter453*inter476 + inter408*inter415*inter441*inter453*inter464) - inter75*inter80*inter91*inter98*k_torsion*pn - inter76*inter79*pow(inter91, 2)*k_torsion*pow(pn, 2);
        }
    }
}


template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
void
T_Molecular_potential_energy_torsion_angle_hessian_Fourier<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle, std::vector<Molar_energy_hessian_quantity>& hessian)const
{
    /*T_Molecular_covalent_structure_torsion_angle_hessian<ConformationType, CovalentStructure> torsion_angle_hessian;
      std::array<FT,12> g = torsion_angle_hessian(C, S, angle);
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
          hessian[3*S.get_model_position(S.get_particle_rep(angle, i))+j] += g[3*i+j]*val/Unit_system_traits::angstroms;*/
}

template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
void
T_Molecular_potential_energy_torsion_angle_hessian_Ryckaert_Bellemans<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle, std::vector<Molar_energy_hessian_quantity>& hessian)const
{
    /*T_Molecular_covalent_structure_torsion_angle_hessian<ConformationType, CovalentStructure> torsion_angle_hessian;
      std::array<FT,12> g = torsion_angle_hessian(C, S, angle);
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
          hessian[3*S.get_model_position(S.get_particle_rep(angle, i))+j] += g[3*i+j]*val*Unit_system_traits::radians/Unit_system_traits::angstroms;*/
}

template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
void
T_Molecular_potential_energy_torsion_angle_hessian_in_linear_structure<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const Torsion_angle_rep& angle, Matrix<FT>& hessian)const
{

}


template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
void T_Molecular_potential_energy_electrostatic_hessian<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const std::pair<Particle_rep, Particle_rep>& p, Matrix<FT>& hessian)const{

    std::array<int,2> indexes = {S.get_model_position(p.first),S.get_model_position(p.second)};

    auto eps0  = PotentialEnergyParameters::get_dielectric_constant(S, p.first, p.second).value();
    if(eps0 == 0) return;

    FT xi = S.get_x(C, p.first);
    FT yi = S.get_y(C, p.first);
    FT zi = S.get_z(C, p.first);
    FT xj = S.get_x(C, p.second);
    FT yj = S.get_y(C, p.second);
    FT zj = S.get_z(C, p.second);

    auto qi  = PotentialEnergyParameters::get_electrostatic_charge(S, p.first).value();
    auto qj  = PotentialEnergyParameters::get_electrostatic_charge(S, p.second).value();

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


template <class ConformationType, class CovalentStructure, class PotentialEnergyParameters>
void T_Molecular_potential_energy_Lennard_Jones_hessian<ConformationType, CovalentStructure, PotentialEnergyParameters>::operator()(const ConformationType& C, const CovalentStructure& S, const std::pair<Particle_rep, Particle_rep>& p, Matrix<FT>& hessian)const{

    std::array<int,2> indexes = {S.get_model_position(p.first),S.get_model_position(p.second)};

    auto LJ_eps = PotentialEnergyParameters::get_Lennard_Jones_epsilon_constant(S, p.first, p.second).value();
    auto LJ_r = PotentialEnergyParameters::get_Lennard_Jones_repulsive_constant(S, p.first, p.second).value();
    auto LJ_a = PotentialEnergyParameters::get_Lennard_Jones_attractive_constant(S, p.first, p.second).value();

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

#ifndef BOOST_NO_CXX11_VARIADIC_TEMPLATES
template <class Visitor, class Term, typename... Terms>
void
T_Molecular_potential_energy_hessian_contribution<Visitor, Term, Terms...>::operator()(const Conformation& C, const Covalent_structure& S, Matrix<FT>& hessian)const
{
    T_Molecular_potential_energy_hessian_contribution<Visitor, Term>()(C, S, hessian);
    T_Molecular_potential_energy_hessian_contribution<Visitor, Terms...>()(C, S, hessian);
}
template <class Visitor, class Term>
void
T_Molecular_potential_energy_hessian_contribution<Visitor, Term>::operator()(const Conformation& C, const Covalent_structure& S, Matrix<FT>& hessian)const
{
    Term term;
    if(hessian.empty())
    {
        hessian.resize(3*std::distance(S.particles_begin(), S.particles_end()),3*std::distance(S.particles_begin(), S.particles_end()),0.);
        //hessian.reserve(3*std::distance(S.particles_begin(), S.particles_end()));
    }
    for(typename Visitor::Iterator it = Visitor::begin(S); it != Visitor::end(S); it++)
        term(C, S, *it, hessian);
}
#else
template <class Visitor, class Term>
void
T_Molecular_potential_energy_hessian_contribution<Visitor, Term>::operator()(const Conformation& C, const Covalent_structure& S, std::vector<Molar_energy_hessian_quantity>& hessian)const
{
    if(hessian.empty())
    {
        hessian.resize(3*std::distance(S.particles_begin(), S.particles_end()), 0.*Molar_energy_hessian_quantity());
        hessian.reserve(3*std::distance(S.particles_begin(), S.particles_end()));
    }
    Term term;
    for(typename Visitor::Iterator it = Visitor::begin(S); it != Visitor::end(S); it++)
        term(C, S, *it, hessian);
}
#endif


#ifndef BOOST_NO_CXX11_VARIADIC_TEMPLATES
template <class Contribution, typename... Contributions>
void
T_Molecular_potential_energy_hessian<Contribution, Contributions...>::operator()(const Conformation& C, const Covalent_structure& S, std::vector<Molar_energy_hessian_quantity>& hessian)const
{
    T_Molecular_potential_energy_hessian<Contribution>()(C, S, hessian);
    T_Molecular_potential_energy_hessian<Contributions...>()(C, S, hessian);
}
template <class Contribution>
void
T_Molecular_potential_energy_hessian<Contribution>::operator()(const Conformation& C, const Covalent_structure& S, std::vector<Molar_energy_hessian_quantity>& hessian)const
{
    Contribution c;
    if(hessian.empty())
    {
        hessian.resize(3*std::distance(S.particles_begin(), S.particles_end()), 0.*Molar_energy_hessian_quantity());
        hessian.reserve(3*std::distance(S.particles_begin(), S.particles_end()));
    }
    c(C, S, hessian);
}
#endif

template <class MolecularPotentialEnergy, class PotentialEnergyParameters>
void
T_Molecular_potential_energy_numerical_hessian<MolecularPotentialEnergy, PotentialEnergyParameters>::operator()
(const Conformation& C, const Covalent_structure& S, Matrix<FT>& hessian, const FT& epsilon)const
{
    MolecularPotentialEnergy energy;
    std::size_t dim = SBL::Models::T_Conformation_traits<Conformation>::dimension(C);
    hessian.resize(dim,dim,0);
    //hessian.resize(dim, 0.*Molar_energy_hessian_quantity());
    Conformation Cx = C;
    for(std::size_t i = 0; i < dim; i++)
    {
        for(int j = 0; j < dim; j++){
            if( i == j){
                SBL::Models::T_Conformation_traits<Conformation>::at(Cx, i) = SBL::Models::T_Conformation_traits<Conformation>::at(C, i) - epsilon;
                FT a = energy(Cx,S).value();

                SBL::Models::T_Conformation_traits<Conformation>::at(Cx, i) = SBL::Models::T_Conformation_traits<Conformation>::at(C, i);
                FT b = energy(Cx,S).value();

                SBL::Models::T_Conformation_traits<Conformation>::at(Cx, i) = SBL::Models::T_Conformation_traits<Conformation>::at(C, i) + epsilon;
                FT c = energy(Cx,S).value();

                SBL::Models::T_Conformation_traits<Conformation>::at(Cx, i) = SBL::Models::T_Conformation_traits<Conformation>::at(C, i);

                hessian.at(i,j) = 1./(epsilon*epsilon) * (a - 2*b + c);
            }
            else{
                SBL::Models::T_Conformation_traits<Conformation>::at(Cx, i) = SBL::Models::T_Conformation_traits<Conformation>::at(C, i) - epsilon;
                SBL::Models::T_Conformation_traits<Conformation>::at(Cx, j) = SBL::Models::T_Conformation_traits<Conformation>::at(C, j) - epsilon;
                FT a = energy(Cx,S).value();

                SBL::Models::T_Conformation_traits<Conformation>::at(Cx, i) = SBL::Models::T_Conformation_traits<Conformation>::at(C, i) + epsilon;
                SBL::Models::T_Conformation_traits<Conformation>::at(Cx, j) = SBL::Models::T_Conformation_traits<Conformation>::at(C, j) + epsilon;
                FT b = energy(Cx,S).value();

                SBL::Models::T_Conformation_traits<Conformation>::at(Cx, i) = SBL::Models::T_Conformation_traits<Conformation>::at(C, i) + epsilon;
                SBL::Models::T_Conformation_traits<Conformation>::at(Cx, j) = SBL::Models::T_Conformation_traits<Conformation>::at(C, j) - epsilon;
                FT c = energy(Cx,S).value();

                SBL::Models::T_Conformation_traits<Conformation>::at(Cx, i) = SBL::Models::T_Conformation_traits<Conformation>::at(C, i) - epsilon;
                SBL::Models::T_Conformation_traits<Conformation>::at(Cx, j) = SBL::Models::T_Conformation_traits<Conformation>::at(C, j) + epsilon;
                FT d = energy(Cx,S).value();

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
