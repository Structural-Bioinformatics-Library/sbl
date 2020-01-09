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
#ifndef _SBL_MODELS_UNIT_SYSTEM_TRAITS_BASE_UNITS_HPP_
#define _SBL_MODELS_UNIT_SYSTEM_TRAITS_BASE_UNITS_HPP_

/** \file Unit_system_traits_base_units.hpp
   \brief Base units used in models of UnitSystemTraits.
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


namespace SBL {

  namespace Models {

      //Base units

    struct Nanometer_base_unit :
      boost::units::base_unit<Nanometer_base_unit, boost::units::length_dimension, 1>
    {
      static std::string name(){return "nanometer";}
      static std::string symbol(){return "nm";}
    };

    struct Angstrom_base_unit :
      boost::units::base_unit<Angstrom_base_unit, boost::units::length_dimension, 2>
    {
      static std::string name(){return "angstrom";}
      static std::string symbol(){return "A";}
    };

    struct Dalton_base_unit :
      boost::units::base_unit<Dalton_base_unit, boost::units::mass_dimension, 3>
    {
      static std::string name(){return "dalton";}
      static std::string symbol(){return "D";}
    };
      
    struct Picosecond_base_unit :
      boost::units::base_unit<Picosecond_base_unit, boost::units::time_dimension, 4>
    {
      static std::string name(){return "picosecond";}
      static std::string symbol(){return "ps";}
    };
      
    struct AKMA_time_base_unit :
      boost::units::base_unit<AKMA_time_base_unit, boost::units::time_dimension, 5>
    {
      static std::string name(){return "AKMA time";}
      static std::string symbol(){return "AT";}
    };
      
    struct Kelvin_base_unit :
      boost::units::base_unit<Kelvin_base_unit, boost::units::temperature_dimension, 6>
    {
      static std::string name(){return "kelvin";}
      static std::string symbol(){return "K";}
    };
      
    struct Radian_base_unit :
      boost::units::base_unit<Radian_base_unit, boost::units::plane_angle_dimension, 7>
    {
      static std::string name(){return "radian";}
      static std::string symbol(){return "rad";}
    };
      
    struct Degree_base_unit :
      boost::units::base_unit<Degree_base_unit, boost::units::plane_angle_dimension, 8>
    {
      static std::string name(){return "degree";}
      static std::string symbol(){return "°";}
    };
      
    struct Mole_base_unit :
      boost::units::base_unit<Mole_base_unit, boost::units::amount_dimension, 9>
    {
      static std::string name(){return "mole";}
      static std::string symbol(){return "mol";}
    };
      
    struct Q_electron_base_unit :
      boost::units::base_unit<Q_electron_base_unit, boost::units::electric_charge_dimension, 10>
    {
      static std::string name(){return "q electron";}
      static std::string symbol(){return "Q";}
    };

    // static Q_electron_base_unit q_electron;
    
  } // namespace Models

} // namespace SBL

BOOST_UNITS_DEFINE_CONVERSION_FACTOR(SBL::Models::Nanometer_base_unit, boost::units::si::length, double, 1.e-9);
BOOST_UNITS_DEFINE_CONVERSION_FACTOR(SBL::Models::Angstrom_base_unit, boost::units::si::length, double, 1.e-10);
BOOST_UNITS_DEFINE_CONVERSION_FACTOR(SBL::Models::Dalton_base_unit, boost::units::si::mass, double, 1.660530000002e-27);
BOOST_UNITS_DEFINE_CONVERSION_FACTOR(SBL::Models::AKMA_time_base_unit, boost::units::si::time, double, 4.8887e-14);
BOOST_UNITS_DEFINE_CONVERSION_FACTOR(SBL::Models::Picosecond_base_unit, boost::units::si::time, double, 1.e-12);
BOOST_UNITS_DEFINE_CONVERSION_FACTOR(SBL::Models::Kelvin_base_unit, boost::units::si::temperature, double, 1.);
BOOST_UNITS_DEFINE_CONVERSION_FACTOR(SBL::Models::Radian_base_unit, boost::units::si::plane_angle, double, 1.);
BOOST_UNITS_DEFINE_CONVERSION_FACTOR(SBL::Models::Degree_base_unit, boost::units::si::plane_angle, double, 3.141592653589793/180.);
BOOST_UNITS_DEFINE_CONVERSION_FACTOR(SBL::Models::Mole_base_unit, boost::units::si::amount, double, 1.);
BOOST_UNITS_DEFINE_CONVERSION_FACTOR(SBL::Models::Q_electron_base_unit, boost::units::si::electric_charge, double, 1./18.22615);

#endif
