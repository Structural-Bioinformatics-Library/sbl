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
#ifndef _SBL_MODELS_UNIT_SYSTEM_TRAITS_AKMA_HPP_
#define _SBL_MODELS_UNIT_SYSTEM_TRAITS_AKMA_HPP_

/** \file Unit_system_traits_AKMA.hpp
   \brief Model of UnitSystemTraits for AKMA.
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

namespace SBL {

  namespace Models {

    //List of classes
    template <class FT> class T_Unit_system_traits_AKMA;
    
    /**
       \sbl_add_package_main_class{UnitSystemTraits, T_Unit_system_traits_AKMA,
       Traits class defining the types used in the AKMA unit system,
       Traits class defining the types used in the AKMA unit system.
       }
    */
    template <class NT = double>
    class T_Unit_system_traits_AKMA
    {

      //Unit system
            
    public:

      typedef NT FT;
      
      typedef typename boost::units::make_system<Angstrom_base_unit, Dalton_base_unit, AKMA_time_base_unit, Kelvin_base_unit, Radian_base_unit, Mole_base_unit, Q_electron_base_unit>::type    System;
      

      //Units
            
    public:
      
      typedef boost::units::unit<boost::units::length_dimension, System>          Length_unit;
      
      typedef boost::units::unit<boost::units::mass_dimension, System>            Mass_unit;
      
      typedef boost::units::unit<boost::units::time_dimension, System>            Time_unit;
      
      typedef boost::units::unit<boost::units::temperature_dimension, System>     Temperature_unit;
      
      typedef boost::units::unit<boost::units::plane_angle_dimension, System>     Angle_unit;
      
      typedef boost::units::unit<boost::units::amount_dimension, System>          Amount_unit;
      
      typedef boost::units::unit<boost::units::electric_charge_dimension, System> Charge_unit;
      
      typedef boost::units::unit<boost::units::energy_dimension, System>          Energy_unit;
      
      friend std::ostream& operator<<(std::ostream& out, const Energy_unit& u)
      {
	out << "kCal";
	return out;
      }
      
      typedef boost::units::unit<boost::units::molar_energy_dimension, System>    Molar_energy_unit;

      friend std::ostream& operator<<(std::ostream& out, const Molar_energy_unit& u)
      {
	out << "kCal/mol";
	return out;
      }
      
      //Quantities
            
    public:
      
      typedef boost::units::quantity<Length_unit,FT>                             Length_quantity;
      
      typedef boost::units::quantity<Mass_unit,FT>                               Mass_quantity;
      
      typedef boost::units::quantity<Time_unit,FT>                               Time_quantity;
      
      typedef boost::units::quantity<Temperature_unit,FT>                        Temperature_quantity;
      
      typedef boost::units::quantity<Angle_unit,FT>                              Angle_quantity;
      
      typedef boost::units::quantity<Amount_unit,FT>                             Amount_quantity;
      
      typedef boost::units::quantity<Charge_unit,FT>                             Charge_quantity;
      
      typedef boost::units::quantity<Energy_unit,FT>                             Energy_quantity;
      
      typedef boost::units::quantity<Molar_energy_unit,FT>                       Molar_energy_quantity;

      //Default units
      
    public:

      static Length_unit        angstrom;
      static Length_unit        angstroms;
      static Length_quantity    nanometer;
      static Length_quantity    nanometers;
      static Mass_unit          dalton;
      static Mass_unit          daltons;
      static Time_unit          T;
      static Time_quantity      picosecond;
      static Time_quantity      picoseconds;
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
      static Energy_unit        kilocalorie;
      static Energy_unit        kilocalories;
      static Energy_quantity    kilojoule;
      static Energy_quantity    kilojoules;
      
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
      static const FT& value(const Quantity& q){return q.value();}
      
    };//end class T_Unit_system_traits_AKMA

    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Length_unit T_Unit_system_traits_AKMA<FT>::angstrom;

    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Length_unit T_Unit_system_traits_AKMA<FT>::angstroms;

    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Length_quantity T_Unit_system_traits_AKMA<FT>::nanometer = 10.*T_Unit_system_traits_AKMA<FT>::angstrom;

    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Length_quantity T_Unit_system_traits_AKMA<FT>::nanometers = 10.*T_Unit_system_traits_AKMA<FT>::angstroms;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Mass_unit T_Unit_system_traits_AKMA<FT>::dalton;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Mass_unit T_Unit_system_traits_AKMA<FT>::daltons;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Time_unit T_Unit_system_traits_AKMA<FT>::T;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Time_quantity T_Unit_system_traits_AKMA<FT>::picosecond = 20.455*T_Unit_system_traits_AKMA<FT>::T;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Time_quantity T_Unit_system_traits_AKMA<FT>::picoseconds = 20.455*T_Unit_system_traits_AKMA<FT>::T;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Temperature_unit T_Unit_system_traits_AKMA<FT>::kelvin;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Temperature_unit   T_Unit_system_traits_AKMA<FT>::kelvins;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Angle_unit T_Unit_system_traits_AKMA<FT>::radian;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Angle_unit T_Unit_system_traits_AKMA<FT>::radians;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Angle_quantity T_Unit_system_traits_AKMA<FT>::degree = 3.141592653589793/180.*T_Unit_system_traits_AKMA<FT>::radians;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Angle_quantity T_Unit_system_traits_AKMA<FT>::degrees = 3.141592653589793/180.*T_Unit_system_traits_AKMA<FT>::radians;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Amount_unit T_Unit_system_traits_AKMA<FT>::mole;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Amount_unit T_Unit_system_traits_AKMA<FT>::moles;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Charge_unit T_Unit_system_traits_AKMA<FT>::q_electron;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Charge_quantity T_Unit_system_traits_AKMA<FT>::coulomb = 18.222615*T_Unit_system_traits_AKMA<FT>::q_electron;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Charge_quantity T_Unit_system_traits_AKMA<FT>::coulombs = 18.222615*T_Unit_system_traits_AKMA<FT>::q_electron;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Energy_unit T_Unit_system_traits_AKMA<FT>::kilocalorie;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Energy_unit T_Unit_system_traits_AKMA<FT>::kilocalories;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Energy_quantity T_Unit_system_traits_AKMA<FT>::kilojoule = 0.2390057361377*T_Unit_system_traits_AKMA<FT>::kilocalorie;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Energy_quantity T_Unit_system_traits_AKMA<FT>::kilojoules = 0.2390057361377*T_Unit_system_traits_AKMA<FT>::kilocalories;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Energy_unit T_Unit_system_traits_AKMA<FT>::energy_unit = T_Unit_system_traits_AKMA<FT>::kilocalories;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Length_unit T_Unit_system_traits_AKMA<FT>::length_unit = T_Unit_system_traits_AKMA<FT>::angstroms;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Mass_unit   T_Unit_system_traits_AKMA<FT>::mass_unit = T_Unit_system_traits_AKMA<FT>::daltons;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Time_unit   T_Unit_system_traits_AKMA<FT>::time_unit = T_Unit_system_traits_AKMA<FT>::T;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Charge_unit T_Unit_system_traits_AKMA<FT>::charge_unit = T_Unit_system_traits_AKMA<FT>::q_electron;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Amount_unit T_Unit_system_traits_AKMA<FT>::amount_unit = T_Unit_system_traits_AKMA<FT>::moles;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Angle_unit  T_Unit_system_traits_AKMA<FT>::angle_unit = T_Unit_system_traits_AKMA<FT>::radians;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Temperature_unit   T_Unit_system_traits_AKMA<FT>::temp_unit = T_Unit_system_traits_AKMA<FT>::kelvins;
    
  } // namespace Models

} // namespace SBL

//Conversions have to be done outside of any scope. Also, template
//cannot be used, so that it is defined only for double. This limits
//for now the inclusion of these models to one per program.
      
BOOST_UNITS_DEFINE_CONVERSION_FACTOR(SBL::Models::T_Unit_system_traits_AKMA<>::Energy_unit, boost::units::si::energy, double, 4184.);

namespace std
{
  std::ostream& operator<<(std::ostream& out, const SBL::Models::T_Unit_system_traits_AKMA<>::Energy_unit& u)
  {
    out << "kCal";
    return out;
  }
  std::ostream& operator<<(std::ostream& out, const SBL::Models::T_Unit_system_traits_AKMA<>::Molar_energy_unit& u)
  {
    out << "kCal/mol";
    return out;
  }
}
#endif
