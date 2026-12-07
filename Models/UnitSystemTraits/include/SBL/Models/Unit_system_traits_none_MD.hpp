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
#ifndef _SBL_MODELS_UNIT_SYSTEM_TRAITS_NONE_MD_HPP_
#define _SBL_MODELS_UNIT_SYSTEM_TRAITS_NONE_MD_HPP_

/** \file Unit_system_traits_none_MD.hpp
   \brief Model of a dimensionless UnitSystemTraits for MD.
   \author F. Cazals and T. Dreyfus
   \details 
   <b>Namespace</b>: None\n

   <b>Dependency level</b>: 0\n

   <b>Dependency list</b>: None\n
 
   <b>External Dependency list</b> :  


   \li boost/units
*/

namespace SBL {

  namespace Models {

    //List of classes
    template <class FT> class T_Unit_system_traits_none_MD;
    
    /**
       \sbl_add_package_main_class{UnitSystemTraits, T_Unit_system_traits_none_MD,
       Traits class defining dimensionless types for MD,
       Traits class defining dimensionless types for MD.
       }
    */
    template <class NT = double>
    class T_Unit_system_traits_none_MD
    {
      
      //Units
            
    public:

      typedef NT          FT;
      
      typedef FT          Length_unit;
      
      typedef FT          Mass_unit;
      
      typedef FT          Time_unit;
      
      typedef FT          Temperature_unit;
      
      typedef FT          Angle_unit;
      
      typedef FT          Amount_unit;
      
      typedef FT          Charge_unit;
      
      typedef FT          Energy_unit;
      
      typedef FT          Molar_energy_unit;
      
      //Quantities
            
    public:
      
      typedef FT          Length_quantity;
      
      typedef FT          Mass_quantity;
      
      typedef FT          Time_quantity;
      
      typedef FT          Temperature_quantity;
      
      typedef FT          Angle_quantity;
      
      typedef FT          Amount_quantity;
      
      typedef FT          Charge_quantity;
      
      typedef FT          Energy_quantity;
      
      typedef FT          Molar_energy_quantity;

      //Default units
      
    public:

      static Length_unit        nanometer;
      static Length_unit        nanometers;
      static Length_quantity    angstrom;
      static Length_quantity    angstroms;
      static Mass_unit          dalton;
      static Mass_unit          daltons;
      static Time_unit          picosecond;
      static Time_unit          picoseconds;
      static Time_quantity      T;
      static Temperature_unit   kelvin;
      static Temperature_unit   kelvins;
      static Angle_unit         radian;
      static Angle_unit         radians;
      static Angle_quantity     degree;
      static Angle_quantity     degrees;
      static Amount_unit        mole;
      static Amount_unit        moles;
      static Charge_unit        q_electron;
      static Charge_quantity    coulomb;
      static Charge_quantity    coulombs;
      static Energy_unit        kilojoule;
      static Energy_unit        kilojoules;
      static Energy_quantity    kilocalorie;
      static Energy_quantity    kilocalories;
      
      static Length_unit        length_unit;
      static Mass_unit          mass_unit;
      static Time_unit          time_unit;
      static Energy_unit        energy_unit;
      static Charge_unit        charge_unit;
      static Amount_unit        amount_unit;
      static Angle_unit         angle_unit;
      static Temperature_unit   temp_unit;

    public:

      template <class Quantity>
      static const FT& value(const Quantity& q){return q;}
      
    };//end class T_Unit_system_traits_none_MD

    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Length_unit T_Unit_system_traits_none_MD<FT>::nanometer = 1;

    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Length_unit T_Unit_system_traits_none_MD<FT>::nanometers = 1;

    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Length_quantity T_Unit_system_traits_none_MD<FT>::angstrom = 0.1*T_Unit_system_traits_none_MD<FT>::nanometer;

    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Length_quantity T_Unit_system_traits_none_MD<FT>::angstroms = 0.1*T_Unit_system_traits_none_MD<FT>::nanometers;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Mass_unit T_Unit_system_traits_none_MD<FT>::dalton = 1;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Mass_unit T_Unit_system_traits_none_MD<FT>::daltons = 1;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Time_unit T_Unit_system_traits_none_MD<FT>::picosecond = 1;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Time_unit T_Unit_system_traits_none_MD<FT>::picoseconds = 1;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Time_quantity T_Unit_system_traits_none_MD<FT>::T = 0.048887*T_Unit_system_traits_none_MD<FT>::picosecond;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Temperature_unit T_Unit_system_traits_none_MD<FT>::kelvin = 1;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Temperature_unit   T_Unit_system_traits_none_MD<FT>::kelvins = 1;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Angle_unit T_Unit_system_traits_none_MD<FT>::radian = 1;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Angle_unit T_Unit_system_traits_none_MD<FT>::radians = 1;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Angle_quantity T_Unit_system_traits_none_MD<FT>::degree = 180./3.141592653589793*T_Unit_system_traits_none_MD<FT>::radians;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Angle_quantity T_Unit_system_traits_none_MD<FT>::degrees = 180./3.141592653589793*T_Unit_system_traits_none_MD<FT>::radians;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Amount_unit T_Unit_system_traits_none_MD<FT>::mole = 1;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Amount_unit T_Unit_system_traits_none_MD<FT>::moles = 1;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Charge_unit T_Unit_system_traits_none_MD<FT>::q_electron;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Charge_quantity T_Unit_system_traits_none_MD<FT>::coulomb = 18.222615*T_Unit_system_traits_none_MD<FT>::q_electron;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Charge_quantity T_Unit_system_traits_none_MD<FT>::coulombs = 18.222615*T_Unit_system_traits_none_MD<FT>::q_electron;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Energy_unit T_Unit_system_traits_none_MD<FT>::kilojoule = 1;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Energy_unit T_Unit_system_traits_none_MD<FT>::kilojoules = 1;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Energy_quantity T_Unit_system_traits_none_MD<FT>::kilocalorie = 4.184*T_Unit_system_traits_none_MD<FT>::kilojoules;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Energy_quantity T_Unit_system_traits_none_MD<FT>::kilocalories = 4.184*T_Unit_system_traits_none_MD<FT>::kilojoules;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Energy_unit T_Unit_system_traits_none_MD<FT>::energy_unit = T_Unit_system_traits_none_MD<FT>::kilocalories;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Length_unit T_Unit_system_traits_none_MD<FT>::length_unit = T_Unit_system_traits_none_MD<FT>::nanometers;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Mass_unit   T_Unit_system_traits_none_MD<FT>::mass_unit = T_Unit_system_traits_none_MD<FT>::daltons;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Time_unit   T_Unit_system_traits_none_MD<FT>::time_unit = T_Unit_system_traits_none_MD<FT>::picoseconds;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Charge_unit T_Unit_system_traits_none_MD<FT>::charge_unit = T_Unit_system_traits_none_MD<FT>::q_electron;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Amount_unit T_Unit_system_traits_none_MD<FT>::amount_unit = T_Unit_system_traits_none_MD<FT>::moles;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Angle_unit  T_Unit_system_traits_none_MD<FT>::angle_unit = T_Unit_system_traits_none_MD<FT>::radians;
      
    template <class FT>
    typename T_Unit_system_traits_none_MD<FT>::Temperature_unit   T_Unit_system_traits_none_MD<FT>::temp_unit = T_Unit_system_traits_none_MD<FT>::kelvins;
    
  } // namespace Models

} // namespace SBL

#endif
