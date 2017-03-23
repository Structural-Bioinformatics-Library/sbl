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


#ifndef _BOOST_UNITS_QUANTITY_HPP_
#define _BOOST_UNITS_QUANTITY_HPP_
#include <boost/units/quantity.hpp>
#endif

#ifndef _BOOST_UNITS_SYSTEMS_SI_HPP_
#define _BOOST_UNITS_SYSTEMS_SI_HPP_
#include <boost/units/systems/si.hpp>
#endif

#ifndef _BOOST_UNITS_SYSTEMS_CGS_HPP_
#define _BOOST_UNITS_SYSTEMS_CGS_HPP_
#include <boost/units/systems/cgs.hpp>
#endif

#ifndef _BOOST_UNITS_PHYSICAL_DIMENSIONS_HPP_
#define _BOOST_UNITS_PHYSICAL_DIMENSIONS_HPP_
#include <boost/units/physical_dimensions.hpp>
#endif

#ifndef _BOOST_UNITS_IO_HPP_
#define _BOOST_UNITS_IO_HPP_
#include <boost/units/io.hpp>
#endif

#ifndef _BOOST_UNITS_POW_HPP_
#define _BOOST_UNITS_POW_HPP_
#include <boost/units/pow.hpp>
#endif

#ifndef _BOOST_UNITS_BASE_UNITS_METRIC_ANGSTROM_HPP_
#define _BOOST_UNITS_BASE_UNITS_METRIC_ANGSTROM_HPP_
#include <boost/units/base_units/metric/angstrom.hpp>
#endif


namespace SBL {

  namespace Models {

    //List of classes
    template <class FT> class T_Unit_system_traits_AKMA;
    
    /**
       \sbl_add_package_main_class{UnitSystem, T_Unit_system_traits_AKMA,
       Traits class defining the types used in the AKMA unit system,
       Traits class defining the types used in the AKMA unit system.
       }
    */
    template <class FT = double>
    class T_Unit_system_traits_AKMA
    {

      //Base units
            
    public:

      struct Length_base_unit :
	boost::units::base_unit<Length_base_unit, boost::units::length_dimension, 1>
      {
	static std::string name(){return "angstrom";}
	static std::string symbol(){return "A";}
      };

      struct Mass_base_unit :
	boost::units::base_unit<Mass_base_unit, boost::units::mass_dimension, 2>
      {
	static std::string name(){return "dalton";}
	static std::string symbol(){return "dalton";}
      };
      
      struct Time_base_unit :
	boost::units::base_unit<Time_base_unit, boost::units::time_dimension, 3>
      {
	static std::string name(){return "AKMA time";}
	static std::string symbol(){return "AKMA time";}
      };
      
      struct Temperature_base_unit :
	boost::units::base_unit<Temperature_base_unit, boost::units::temperature_dimension, 4>
      {
	static std::string name(){return "kelvin";}
	static std::string symbol(){return "K";}
      };
      
      struct Angle_base_unit :
	boost::units::base_unit<Angle_base_unit, boost::units::plane_angle_dimension, 5>
      {
	static std::string name(){return "radian";}
	static std::string symbol(){return "rad";}
      };
      
      struct Amount_base_unit :
	boost::units::base_unit<Amount_base_unit, boost::units::amount_dimension, 6>
      {
	static std::string name(){return "mole";}
	static std::string symbol(){return "mol";}
      };
      
      struct Charge_base_unit :
	boost::units::base_unit<Charge_base_unit, boost::units::electric_charge_dimension, 7>
      {
	static std::string name(){return "coulomb";}
	static std::string symbol(){return "C";}
      };

      //Unit system
            
    public:
      
      typedef typename boost::units::make_system<Length_base_unit, Mass_base_unit, Time_base_unit, Temperature_base_unit, Angle_base_unit, Amount_base_unit, Charge_base_unit>::type    System;
      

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
      static Mass_unit          dalton;
      static Mass_unit          daltons;
      static Time_unit          T;
      static Temperature_unit   kelvin;
      static Temperature_unit   kelvins;
      static Angle_unit         radian;
      static Angle_unit         radians;
      static Amount_unit        mole;
      static Amount_unit        moles;
      static Charge_unit        coulomb;
      static Charge_unit        coulombs;
      static Energy_unit        kilocalorie;
      static Energy_unit        kilocalories;
      
    };//end class T_Unit_system_traits_AKMA

    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Length_unit T_Unit_system_traits_AKMA<FT>::angstrom;

    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Length_unit T_Unit_system_traits_AKMA<FT>::angstroms;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Mass_unit T_Unit_system_traits_AKMA<FT>::dalton;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Mass_unit T_Unit_system_traits_AKMA<FT>::daltons;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Time_unit T_Unit_system_traits_AKMA<FT>::T;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Temperature_unit T_Unit_system_traits_AKMA<FT>::kelvin;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Temperature_unit   T_Unit_system_traits_AKMA<FT>::kelvins;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Angle_unit T_Unit_system_traits_AKMA<FT>::radian;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Angle_unit T_Unit_system_traits_AKMA<FT>::radians;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Amount_unit T_Unit_system_traits_AKMA<FT>::mole;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Amount_unit T_Unit_system_traits_AKMA<FT>::moles;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Charge_unit T_Unit_system_traits_AKMA<FT>::coulomb;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Charge_unit T_Unit_system_traits_AKMA<FT>::coulombs;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Energy_unit T_Unit_system_traits_AKMA<FT>::kilocalorie;
      
    template <class FT>
    typename T_Unit_system_traits_AKMA<FT>::Energy_unit T_Unit_system_traits_AKMA<FT>::kilocalories;
    
  } // namespace Models

} // namespace SBL

//Conversions have to be done outside of any scope. Also, template
//cannot be used, so that it is defined only for double
      
BOOST_UNITS_DEFINE_CONVERSION_FACTOR(typename SBL::Models::T_Unit_system_traits_AKMA<>::Length_base_unit, boost::units::si::length, double, 1.e-10);
BOOST_UNITS_DEFINE_CONVERSION_FACTOR(SBL::Models::T_Unit_system_traits_AKMA<>::Mass_base_unit, boost::units::si::mass, double, 1.660530000002e-27);
BOOST_UNITS_DEFINE_CONVERSION_FACTOR(SBL::Models::T_Unit_system_traits_AKMA<>::Time_base_unit, boost::units::si::time, double, 4.8887e-14);
BOOST_UNITS_DEFINE_CONVERSION_FACTOR(SBL::Models::T_Unit_system_traits_AKMA<>::Temperature_base_unit, boost::units::si::temperature, double, 1.);BOOST_UNITS_DEFINE_CONVERSION_FACTOR(SBL::Models::T_Unit_system_traits_AKMA<>::Angle_base_unit, boost::units::si::plane_angle, double, 1.);
BOOST_UNITS_DEFINE_CONVERSION_FACTOR(SBL::Models::T_Unit_system_traits_AKMA<>::Amount_base_unit, boost::units::si::amount, double, 1.);
BOOST_UNITS_DEFINE_CONVERSION_FACTOR(SBL::Models::T_Unit_system_traits_AKMA<>::Charge_base_unit, boost::units::si::electric_charge, double, 1.);
BOOST_UNITS_DEFINE_CONVERSION_FACTOR(SBL::Models::T_Unit_system_traits_AKMA<>::Energy_unit, boost::units::si::energy, double, 4184.);

#endif
