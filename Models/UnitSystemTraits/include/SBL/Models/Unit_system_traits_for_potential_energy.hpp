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
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                
//                
#ifndef _SBL_MODELS_UNIT_SYSTEM_TRAITS_FOR_POTENTIAL_ENERGY_HPP_
#define _SBL_MODELS_UNIT_SYSTEM_TRAITS_FOR_POTENTIAL_ENERGY_HPP_

/** \file Unit_system_traits_for_potential_energy.hpp
   \brief Model of UnitSystemTraits for potential energy calculations.
   \author F. Cazals and T. Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  


   \li boost/units
*/


#ifndef _SBL_MODELS_UNIT_SYSTEM_TRAITS_BASE_UNITS_HPP_
#include <SBL/Models/Unit_system_traits_base_units.hpp>
#endif

#ifndef _SBL_MODELS_UNIT_SYSTEM_TRAITS_NONE_AKMA_HPP_
#include <SBL/Models/Unit_system_traits_none_AKMA.hpp>
#endif

#ifndef _SBL_MODELS_UNIT_SYSTEM_TRAITS_NONE_MD_HPP_
#include <SBL/Models/Unit_system_traits_none_MD.hpp>
#endif

namespace SBL {

  namespace Models {

    //List of classes
    template <class UnitSystemTraitsBase> class T_Unit_system_traits_for_potential_energy;
    
    /**
       \sbl_add_package_main_class{UnitSystemTraits, T_Unit_system_traits_for_potential_energy,
       Traits class defining the types used in an input system with eneriched types used in potential energy calculations,
       Traits class defining the types used in an input system with eneriched types used in potential energy calculations.
       }
    */
    template <class UnitSystemTraitsBase>
    class T_Unit_system_traits_for_potential_energy : public UnitSystemTraitsBase
    {
      
    public:

      typedef UnitSystemTraitsBase                                                                   Base;

      typedef typename Base::FT                                                                      FT;
      
      typedef typename boost::units::derived_dimension<boost::units::length_base_dimension, 6>::type LJ_6_dimension;
      typedef boost::units::unit<LJ_6_dimension, typename Base::System>                              LJ_6_unit;
      typedef boost::units::quantity<LJ_6_unit, FT>                                                  LJ_6_quantity;
      
      typedef typename boost::units::derived_dimension<boost::units::length_base_dimension, 12>::type LJ_12_dimension;
      typedef boost::units::unit<LJ_12_dimension, typename Base::System>                              LJ_12_unit;
      typedef boost::units::quantity<LJ_12_unit, FT>                                                  LJ_12_quantity;
      
      typedef typename boost::units::derived_dimension<boost::units::mass_base_dimension, 1,
						       boost::units::time_base_dimension, -2,
						       boost::units::amount_base_dimension, -1>::type Bond_force_constant_dimension;
      typedef boost::units::unit<Bond_force_constant_dimension, typename Base::System>                Bond_force_constant_unit;
      typedef boost::units::quantity<Bond_force_constant_unit, FT>                                    Bond_force_constant_quantity;
      
      typedef typename boost::units::derived_dimension<boost::units::mass_base_dimension, 1,
						       boost::units::time_base_dimension, -2,
						       boost::units::length_base_dimension, 2,
						       boost::units::plane_angle_base_dimension, -2,
						       boost::units::amount_base_dimension, -1>::type Angle_force_constant_dimension;
      typedef boost::units::unit<Angle_force_constant_dimension, typename Base::System>               Angle_force_constant_unit;
      typedef boost::units::quantity<Angle_force_constant_unit, FT>                                   Angle_force_constant_quantity;
      
      typedef typename boost::units::derived_dimension<boost::units::mass_base_dimension, -1,
						       boost::units::time_base_dimension, 4,
						       boost::units::length_base_dimension, -3,
						       boost::units::current_base_dimension,2,
						       boost::units::amount_base_dimension, 1>::type  Dielectric_constant_dimension;
      typedef boost::units::unit<Dielectric_constant_dimension, typename Base::System>                Dielectric_constant_unit;
      typedef boost::units::quantity<Dielectric_constant_unit, FT>                                    Dielectric_constant_quantity;

      
      typedef typename boost::units::derived_dimension<
	boost::units::length_base_dimension, 1,
	boost::units::mass_base_dimension, 1,
	boost::units::time_base_dimension, -2,
	boost::units::amount_base_dimension, -1>::type  Molar_energy_gradient_dimension;
      
      typedef boost::units::unit<
	Molar_energy_gradient_dimension,
	typename Base::System>                          Molar_energy_gradient_unit;

      typedef boost::units::quantity
      <Molar_energy_gradient_unit, FT>                  Molar_energy_gradient_quantity;

        typedef typename boost::units::derived_dimension<
          boost::units::mass_base_dimension, 1,
          boost::units::time_base_dimension, -2,
          boost::units::amount_base_dimension, -1>::type  Molar_energy_hessian_dimension;

        typedef boost::units::unit<
          Molar_energy_hessian_dimension,
          typename Base::System>                          Molar_energy_hessian_unit;

        typedef boost::units::quantity
        <Molar_energy_hessian_unit, FT>                  Molar_energy_hessian_quantity;
      
    };//end class T_Unit_system_traits_for_potential_energy

    //Specializations for dimensionless models
    template <class NT>
    class T_Unit_system_traits_for_potential_energy<T_Unit_system_traits_none_AKMA<NT> > : public T_Unit_system_traits_none_AKMA<NT>
    {
      
    public:

      typedef NT                  FT;
      
      typedef FT                  LJ_6_unit;
      typedef FT                  LJ_6_quantity;
      
      typedef FT                  LJ_12_unit;
      typedef FT                  LJ_12_quantity;
      
      typedef FT                  Bond_force_constant_unit;
      typedef FT                  Bond_force_constant_quantity;
      
      typedef FT                  Angle_force_constant_unit;
      typedef FT                  Angle_force_constant_quantity;
      
      typedef FT                  Dielectric_constant_unit;
      typedef FT                  Dielectric_constant_quantity;
      
      typedef FT                  Molar_energy_gradient_unit;
      typedef FT                  Molar_energy_gradient_quantity;
      
      typedef FT                  Molar_energy_hessian_unit;
      typedef FT                  Molar_energy_hessian_quantity;
      
    };
    template <class NT>
    class T_Unit_system_traits_for_potential_energy<T_Unit_system_traits_none_MD<NT> > : public T_Unit_system_traits_none_MD<NT>
    {
      
    public:
      
      typedef NT                  FT;
      
      typedef FT                  LJ_6_unit;
      typedef FT                  LJ_6_quantity;
      
      typedef FT                  LJ_12_unit;
      typedef FT                  LJ_12_quantity;
      
      typedef FT                  Bond_force_constant_unit;
      typedef FT                  Bond_force_constant_quantity;
      
      typedef FT                  Angle_force_constant_unit;
      typedef FT                  Angle_force_constant_quantity;
      
      typedef FT                  Dielectric_constant_unit;
      typedef FT                  Dielectric_constant_quantity;
      
      typedef FT                  Molar_energy_gradient_unit;
      typedef FT                  Molar_energy_gradient_quantity;
      
      typedef FT                  Molar_energy_hessian_unit;
      typedef FT                  Molar_energy_hessian_quantity;
      
    };
    
  } // namespace Models

} // namespace SBL

#endif
