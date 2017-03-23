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
#ifndef _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_UNITS_HPP_
#define _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_UNITS_HPP_

/**
   \file Molecular_potential_energy_units.hpp
   \brief Definitions of unitse used for the potential energy calculations.
   \author Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 0\n
 
   <b>Dependency list</b> : None\n

   <b>External Dependency list</b> : 

   \li boost
*/


#ifndef _BOOST_UNITS_QUANTITY_HPP_
#define _BOOST_UNITS_QUANTITY_HPP_
#include <boost/units/quantity.hpp>
#endif

#ifndef _BOOST_UNITS_SYSTEMS_SI_HPP_
#define _BOOST_UNITS_SYSTEMS_SI_HPP_
#include <boost/units/systems/si.hpp>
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

  namespace CSB {

    // namespace akma_unit_system
    // {

    //   /*Length unit in angstroms*/
    //   typedef boost::units::make_scaled_unit<boost::units::si::length,
    // 					     boost::units::scale<10, boost::units::static_rational<-10> > >::type
    // 	angstrom_unit;
    //   BOOST_UNITS_STATIC_CONSTANT(angstroms,angstrom_unit);
      
    //   typedef boost::units::derived_dimension<boost::units::length_base_dimension, 6>::type  length_6_dimension;
    //   typedef boost::units::unit<length_6_dimension,
    // 				 boost::units::si::system> length_6_unit;
    //   typedef boost::units::make_scaled_unit<length_6_unit,
    // 					     boost::units::scale<10,
    // 								 boost::units::static_rational<-60> > >::type  angstrom_6_unit;
    //   BOOST_UNITS_STATIC_CONSTANT(angstrom_6,angstrom_6_unit);
    
    //   typedef boost::units::derived_dimension<boost::units::length_base_dimension, 12>::type length_12_dimension;
    //   typedef boost::units::unit<length_12_dimension,
    // 				 boost::units::si::system> length_12_unit;
    //   typedef boost::units::make_scaled_unit<length_12_unit,
    // 					     boost::units::scale<10,
    // 								 boost::units::static_rational<-120> > >::type  angstrom_12_unit;
    //   BOOST_UNITS_STATIC_CONSTANT(angstrom_12,angstrom_12_unit);

    //   /*Mass unit in daltons*/
    //   //1.660530000002e-27 kg
    //   struct dalton_base_unit : boost::units::base_unit<dalton_base_unit, boost::units::si::mass, 10> { };
    //   BOOST_UNITS_DEFINE_CONVERSION_FACTOR(dalton_base_unit, boost::units::si::mass, double, 1.660530000002e-27);
    //   BOOST_UNITS_STATIC_CONSTANT(daltons,dalton_base_unit);
    
    //   /*Charge definitions*/
    //   typedef boost::units::si::electric_charge electric_charge;
    //   BOOST_UNITS_STATIC_CONSTANT(coulombs,electric_charge);

    //   /*Angle definitions*/
    //   typedef boost::units::si::plane_angle     plane_angle;
    //   BOOST_UNITS_STATIC_CONSTANT(radians,plane_angle);

    //   /*Time definitions*/
    //   struct akma_time_base_unit : boost::units::base_unit<akma_time_base_unit, boost::units::si::time, 12> { };
    //   //BOOST_UNITS_DEFINE_CONVERSION_FACTOR(akma_time_base_unit, boost::units::SI::time, double, 4.8887e-14);
    //   BOOST_UNITS_STATIC_CONSTANT(akma_time,akma_time_base_unit);

    //   /*Temperature definitions*/
    //   typedef boost::units::si::temperature     temperature;
    //   BOOST_UNITS_STATIC_CONSTANT(kelvins,temperature);

    //   /*Amount definitions*/
    //   typedef boost::units::si::amount     amount;
    //   BOOST_UNITS_STATIC_CONSTANT(moles,amount);

    //   /*Energy definitions*/
    //   struct kilocalorie_base_unit : boost::units::base_unit<kilocalorie_base_unit, boost::units::si::energy, 11> { };
    //   //BOOST_UNITS_DEFINE_CONVERSION_FACTOR(kilocalorie_base_unit, boost::units::SI::energy, double, 4184);
    //   BOOST_UNITS_STATIC_CONSTANT(kilocalories,kilocalorie_base_unit);

    // }//end namespace akma_unit_system

    // typedef boost::units::make_system<akma_unit_system::angstrom_unit, akma_unit_system::akma_time_base_unit, akma_unit_system::dalton_base_unit, akma_unit_system::plane_angle, akma_unit_system::amount, akma_unit_system::kilocalorie_base_unit, akma_unit_system::electric_charge> akma;
    
    /*Charge definitions*/
    typedef boost::units::si::electric_charge electric_charge;
    BOOST_UNITS_STATIC_CONSTANT(coulombs,electric_charge);

    /*Angle definitions*/
    typedef boost::units::si::plane_angle     plane_angle;
    BOOST_UNITS_STATIC_CONSTANT(radians,plane_angle);
    
    /*Angstrom definitions*/
    typedef boost::units::make_scaled_unit<boost::units::si::length,
					   boost::units::scale<10,
							       boost::units::static_rational<-10> > >::type
      angstrom_unit;
    BOOST_UNITS_STATIC_CONSTANT(angstroms,angstrom_unit);
    BOOST_UNITS_STATIC_CONSTANT(meters,boost::units::si::length);

    /*Lennard Jones length terms definitions*/
    typedef boost::units::derived_dimension<boost::units::length_base_dimension, 6>::type  length_6_dimension;
    typedef boost::units::derived_dimension<boost::units::length_base_dimension, 12>::type length_12_dimension;
    typedef boost::units::unit<length_6_dimension,
			       boost::units::si::system> length_6_unit;
    typedef boost::units::make_scaled_unit<length_6_unit,
					   boost::units::scale<10,
							       boost::units::static_rational<-60> > >::type  angstrom_6_unit;
    BOOST_UNITS_STATIC_CONSTANT(angstrom_6,angstrom_6_unit);
    
    typedef boost::units::unit<length_12_dimension,
			       boost::units::si::system> length_12_unit;
    typedef boost::units::make_scaled_unit<length_12_unit,
					   boost::units::scale<10,
							       boost::units::static_rational<-120> > >::type  angstrom_12_unit;
    BOOST_UNITS_STATIC_CONSTANT(angstrom_12,angstrom_12_unit);
    
    /*Energy per mole definitions*/
    typedef boost::units::unit<boost::units::molar_energy_dimension, boost::units::si::system> molar_energy_unit;
    BOOST_UNITS_STATIC_CONSTANT(joules_per_mole,molar_energy_unit);  

    /*Dielectric constant definitions*/
    /// derived dimension for the dielectric constant : M^-1 L^-3 T^2 N Q^2
    typedef boost::units::derived_dimension<boost::units::amount_base_dimension, 1,
					    boost::units::mass_base_dimension, -1,
					    boost::units::time_base_dimension, 4,
					    boost::units::length_base_dimension, -3,
					    boost::units::current_base_dimension,2>::type
      dielectric_constant_dimension;
    
    typedef boost::units::unit<dielectric_constant_dimension,
			       boost::units::si::system>
    dielectric_constant_unit; 

    
    /*Bond energy constant definitions*/
    /// derived dimension for energy : M T^-2 A-1
    typedef boost::units::derived_dimension<boost::units::mass_base_dimension, 1,
					    boost::units::time_base_dimension, -2,
					    boost::units::amount_base_dimension, -1>::type   bond_energy_constant_dimension;
    typedef boost::units::unit<bond_energy_constant_dimension,
			       boost::units::si::system> bond_energy_constant_unit;

    /*Angle energy constant definitions*/
    /// derived dimension for energy : L^2 M T^-2 N-1 A-2
    typedef boost::units::derived_dimension<boost::units::mass_base_dimension, 1,
			      boost::units::time_base_dimension, -2,
			      boost::units::length_base_dimension, 2,
			      boost::units::amount_base_dimension, -1,
			      boost::units::plane_angle_base_dimension, -2>::type   angle_energy_constant_dimension;
    typedef boost::units::unit<angle_energy_constant_dimension,  boost::units::si::system> angle_energy_constant_unit;

  } // namespace CSB

} // namespace SBL


#endif
