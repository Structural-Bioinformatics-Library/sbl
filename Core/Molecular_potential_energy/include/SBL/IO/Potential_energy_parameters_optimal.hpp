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
// Contact       : sbl-contact@inria.fr
//                
//

#ifndef _SBL_IO_POTENTIAL_ENERGY_PARAMETERS_OPTIMAL_HPP_
#define _SBL_IO_POTENTIAL_ENERGY_PARAMETERS_OPTIMAL_HPP_

/**
   \file Potential_energy_parameters_optimal.hpp
   \brief Optimized representation of force field parameters for potential energy calculations.
   \author Frederic Cazals and Augustin Chevallier
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> : 


   <b>External Dependency list</b> : 

   \li CGAL

   \li Boost
*/

#include <SBL/IO/Potential_energy_parameters.hpp>

#include <boost/units/cmath.hpp>

namespace SBL
{
  namespace IO
  {




    template <class CovalentStructure, class UnitSystemTraits>//,  class GetParticleName = T_Get_particle_name_default<CovalentStructure>, class FT = double>
    class T_Potential_energy_parameters_optimal// : public SBL::IO::Loader_base
    {

    public:

      typedef T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>     Self;

      typedef UnitSystemTraits                                         Unit_system_traits;

      typedef typename CovalentStructure::Particle_rep                 Particle_rep;
      typedef typename CovalentStructure::Bond_rep                     Bond_rep;
      typedef typename CovalentStructure::Bond_angle_rep               Bond_angle_rep;
      typedef typename CovalentStructure::Torsion_angle_rep            Torsion_angle_rep;


      //bond constants
      static std::vector<typename UnitSystemTraits::Length_quantity>                s_equilibrium_bond_lengths;
      static std::vector<typename UnitSystemTraits::Bond_force_constant_quantity>   s_bond_length_force_constants;

      //bond angle constants
      static std::vector<typename UnitSystemTraits::Angle_quantity>                 s_equilibrium_bond_angles;
      static std::vector<typename UnitSystemTraits::Angle_force_constant_quantity>  s_bond_angle_force_constants;
      //Urey Bradley
      static std::vector<typename UnitSystemTraits::Length_quantity>                s_Urey_Bradley_equilibrium_constants;
      static std::vector<typename UnitSystemTraits::Bond_force_constant_quantity>   s_Urey_Bradley_force_constants;

      
      static std::vector<unsigned> s_secondary_structure;
      static std::vector<typename UnitSystemTraits::Molar_energy_quantity> s_dihedral_coefficients;
      
      static std::vector<typename UnitSystemTraits::LJ_6_quantity>         s_Lennard_Jones_attractive_constants;
      static std::vector<typename UnitSystemTraits::LJ_12_quantity>         s_Lennard_Jones_repulsive_constants;

      //torsion angles constants
      //static std::vector<typename UnitSystemTraits::Angle_quantity>                 s_equilibrium_torsion_angles;
      //static std::vector<typename UnitSystemTraits::Molar_energy_quantity>          s_torsion_angle_force_constants;
      //static std::vector<unsigned int>                                              s_torsion_angle_periods;
      static std::vector<std::tuple<unsigned,typename UnitSystemTraits::Angle_quantity,typename UnitSystemTraits::Molar_energy_quantity>> s_torsion_angle_parameters;
      static std::vector<std::tuple<unsigned,typename UnitSystemTraits::Angle_quantity,typename UnitSystemTraits::Angle_force_constant_quantity> > s_improper_angle_parameters;

      //TODO impropers constants

      //non bonded LJ constants
      static std::vector<typename UnitSystemTraits::Length_quantity>                  s_sigma_constants;
      //static std::vector<typename UnitSystemTraits::LJ_12_quantity>                 s_LJ_12_constants;
      static std::vector<typename UnitSystemTraits::Molar_energy_quantity>          s_Lennard_Jones_epsilon_constants;
      static double                                                                 s_LJ_scale;
      static double                                                                 s_Coulomb_scale;
      static double                                                                 s_LJ14_scale;
      static double                                                                 s_Coulomb14_scale;

      static bool                                                                   s_ignore_1_3_interactions;


      //non bonded Coulomb
      static std::vector<typename UnitSystemTraits::Charge_quantity>                s_electrostatic_charges;
      //static std::vector<typename UnitSystemTraits::Dielectric_constant_quantity>   s_dielectric_constants;

    public:

      //For bond length potential energy calculations
      //static inline typename UnitSystemTraits::Length_quantity get_equilibrium_bond_length(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q);
      static inline typename UnitSystemTraits::Length_quantity get_equilibrium_bond_length(const CovalentStructure& C, const Bond_rep& b){
        return s_equilibrium_bond_lengths[b.parameter_index];
      }

      //name rk_r in Wales code
      static inline typename UnitSystemTraits::Bond_force_constant_quantity get_bond_length_force_constant(const CovalentStructure& C, const Bond_rep& b){
        return s_bond_length_force_constants[b.parameter_index];
      }

      //For bond angle potential energy calculations
      static inline typename UnitSystemTraits::Angle_quantity get_equilibrium_bond_angle(const CovalentStructure& C, const Bond_angle_rep& b){
        return s_equilibrium_bond_angles[b.parameter_index];
      }

      //name rk_theta in Wales code
      static inline typename UnitSystemTraits::Angle_force_constant_quantity  get_bond_angle_force_constant(const CovalentStructure& C, const Bond_angle_rep& b){
        return s_bond_angle_force_constants[b.parameter_index];
      }

      //For bond angle potential energy calculations
      static inline typename UnitSystemTraits::Length_quantity get_equilibrium_Urey_Bradley(const CovalentStructure& C, const Bond_angle_rep& b)
      {
        return s_Urey_Bradley_equilibrium_constants[b.parameter_index];	
      }

      ///For bond angle potential energy calculations
      static inline typename UnitSystemTraits::Bond_force_constant_quantity get_Urey_Bradley_force_constant(const CovalentStructure& C, const Bond_angle_rep& b)
      {
	return s_Urey_Bradley_force_constants[b.parameter_index];
      }

      //For torsion angle potential energy calculations
      /*static inline const std::map<unsigned, typename UnitSystemTraits::Angle_quantity>* get_equilibrium_torsion_angles(const CovalentStructure& C, const Torsion_angle_rep&  ta){
        return s_equilibrium_torsion_angles[ta.parameter_index];
	}

	static inline const std::map<unsigned, typename UnitSystemTraits::Molar_energy_quantity>* get_torsion_angle_force_constants(const CovalentStructure& C, const Torsion_angle_rep&  ta){
        return s_torsion_angle_force_constants[ta.parameter_index];
	}*/

      static inline unsigned int get_torsion_angle_number_of_periods(const CovalentStructure& C, const typename CovalentStructure::Torsion_angle_rep& b){
        return b.number_of_periods;
      }

      static inline std::tuple<unsigned,typename UnitSystemTraits::Angle_quantity,typename UnitSystemTraits::Molar_energy_quantity> get_torsion_angle_parameters(const CovalentStructure& C, const typename CovalentStructure::Torsion_angle_rep& b,unsigned i){
        return s_torsion_angle_parameters[b.parameter_index + i];
      }

      static inline std::tuple<unsigned,typename UnitSystemTraits::Angle_quantity,typename UnitSystemTraits::Angle_force_constant_quantity> get_improper_angle_parameters(const CovalentStructure& C, const typename CovalentStructure::Torsion_angle_rep& b){
        return s_torsion_angle_parameters[b.parameter_index];
      }

      //For improper angle potential energy calculations
      /*static inline typename UnitSystemTraits::Angle_quantity get_equilibrium_improper_angle(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t);

	static inline typename UnitSystemTraits::Angle_force_constant_quantity get_improper_angle_force_constant(const CovalentStructure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t);*/

      /*static inline unsigned get_cmap_resolution(const CovalentStructure& C, const Particle_rep& p1, const Particle_rep& p2, const Particle_rep& p3, const Particle_rep& p4, const Particle_rep& q1, const Particle_rep& q2, const Particle_rep& q3, const Particle_rep& q4);

	static inline const CMap_coefficients_map* get_cmap_coefficients(const CovalentStructure& C, const Particle_rep& p1, const Particle_rep& p2, const Particle_rep& p3, const Particle_rep& p4, const Particle_rep& q1, const Particle_rep& q2, const Particle_rep& q3, const Particle_rep& q4);*/


      //Defines the four coefficients for each secondary structure
      //element.
      //static inline typename UnitSystemTraits::Molar_energy_quantity get_dihedral_coefficient(const CovalentStructure& C, const Particle_rep& p, unsigned i);

      //For vdW potential energy calculations
      static inline typename UnitSystemTraits::LJ_6_quantity  get_Lennard_Jones_attractive_constant(const CovalentStructure& C, Particle_rep p, Particle_rep q){
      if(Self::s_ignore_1_3_interactions && C.are_1_3(p, q))
	return 0;
      
      if(!Self::s_Lennard_Jones_attractive_constants.empty())
	{
	  auto val = Self::s_Lennard_Jones_attractive_constants[p*C.get_number_of_modeled_particles() + q];
	  return val;
	}
      
      
      typename UnitSystemTraits::Length_quantity v = 0.5 * ( s_sigma_constants[C.get_non_bonded_parameters_index(p)] + s_sigma_constants[C.get_non_bonded_parameters_index(q)] );
      auto v2 = v*v;
      return -4.*v2*v2*v2;
      }

      static inline typename UnitSystemTraits::LJ_12_quantity  get_Lennard_Jones_repulsive_constant(const CovalentStructure& C, Particle_rep p, Particle_rep q){
	if(Self::s_ignore_1_3_interactions && C.are_1_3(p, q))
	  return 0;

	if(!Self::s_Lennard_Jones_repulsive_constants.empty())
	  {
	    auto val = Self::s_Lennard_Jones_repulsive_constants[p*C.get_number_of_modeled_particles() + q];
	    return val;
	  }
      
	typename UnitSystemTraits::Length_quantity v = 0.5 * ( s_sigma_constants[C.get_non_bonded_parameters_index(p)] + s_sigma_constants[C.get_non_bonded_parameters_index(q)] );
	auto v2 = v*v;
	typename UnitSystemTraits::LJ_6_quantity v6 = v2*v2*v2;
	typename UnitSystemTraits::LJ_12_quantity v12 = 4.*v6*v6;
	return v12;
      }

      static inline typename UnitSystemTraits::Molar_energy_quantity get_Lennard_Jones_epsilon_constant(const CovalentStructure& C, const Particle_rep& p, const Particle_rep& q){
      if(Self::s_ignore_1_3_interactions && C.are_1_3(p, q))
	return 0;
      
      typename UnitSystemTraits::Molar_energy_quantity eps = 1.*UnitSystemTraits::energy_unit/UnitSystemTraits::amount_unit;

      if(!s_Lennard_Jones_epsilon_constants.empty())
	{
	  eps *= CGAL::sqrt(UnitSystemTraits::value(s_Lennard_Jones_epsilon_constants[C.get_non_bonded_parameters_index(q)])*UnitSystemTraits::value(s_Lennard_Jones_epsilon_constants[C.get_non_bonded_parameters_index(p)]));
	}
	if(C.are_1_4(p,q)){
	  eps *= s_LJ14_scale;
	}
	else
	  eps *= s_LJ_scale;
	return eps;
      }

      static inline typename UnitSystemTraits::Charge_quantity  get_electrostatic_charge(const CovalentStructure& C, const Particle_rep& p){
        return s_electrostatic_charges[C.get_non_bonded_parameters_index(p)];
      }

      static inline typename UnitSystemTraits::Dielectric_constant_quantity get_dielectric_constant(const CovalentStructure& C, const Particle_rep& p, const Particle_rep& q){
      if(Self::s_ignore_1_3_interactions && C.are_1_3(p, q))
	return 0;
        auto eps = 1.*UnitSystemTraits::charge_unit*UnitSystemTraits::charge_unit/UnitSystemTraits::length_unit/UnitSystemTraits::energy_unit*UnitSystemTraits::amount_unit;
        if(C.are_1_4(p, q))
          eps /= Self::s_Coulomb14_scale;
	else
          eps /= Self::s_Coulomb_scale;
        return eps;
      }

      static inline typename UnitSystemTraits::Molar_energy_quantity get_dihedral_coefficient(const CovalentStructure& C, const Particle_rep& p, unsigned i){
	assert(i < 4);
	return Self::s_dihedral_coefficients[Self::s_secondary_structure[p]*4 + i];
      }
      //! @}

    };//end struct T_Potential_energy_parameters



    template <class CovalentStructure, class UnitSystemTraits>
    std::vector<typename UnitSystemTraits::Length_quantity>                T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_equilibrium_bond_lengths;

    template <class CovalentStructure, class UnitSystemTraits>
    std::vector<typename UnitSystemTraits::Bond_force_constant_quantity>   T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_bond_length_force_constants;

    //bond angle constants
    template <class CovalentStructure, class UnitSystemTraits>
    std::vector<typename UnitSystemTraits::Angle_quantity>                 T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_equilibrium_bond_angles;

    template <class CovalentStructure, class UnitSystemTraits>
    std::vector<typename UnitSystemTraits::Angle_force_constant_quantity>  T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_bond_angle_force_constants;

    template <class CovalentStructure, class UnitSystemTraits>
    std::vector<typename UnitSystemTraits::Length_quantity>                T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_Urey_Bradley_equilibrium_constants;
    template <class CovalentStructure, class UnitSystemTraits>
    std::vector<typename UnitSystemTraits::Bond_force_constant_quantity>   T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_Urey_Bradley_force_constants;
    
    template <class CovalentStructure, class UnitSystemTraits>
    std::vector<unsigned>
    T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_secondary_structure;
    
    template <class CovalentStructure, class UnitSystemTraits>
    std::vector<typename UnitSystemTraits::Molar_energy_quantity>
    T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_dihedral_coefficients;
    
    //TODO: Urey Bradley

    //torsion angles constants
    template <class CovalentStructure, class UnitSystemTraits>
    std::vector<std::tuple<unsigned,typename UnitSystemTraits::Angle_quantity,typename UnitSystemTraits::Molar_energy_quantity>> T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_torsion_angle_parameters;
    template <class CovalentStructure, class UnitSystemTraits>
    std::vector<std::tuple<unsigned,typename UnitSystemTraits::Angle_quantity,typename UnitSystemTraits::Angle_force_constant_quantity> > T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_improper_angle_parameters;


    //TODO impropers constants

    //non bonded LJ constants
    template <class CovalentStructure, class UnitSystemTraits>
    std::vector<typename UnitSystemTraits::Length_quantity>                T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_sigma_constants;
    template <class CovalentStructure, class UnitSystemTraits>
    std::vector<typename UnitSystemTraits::LJ_6_quantity>                T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_Lennard_Jones_attractive_constants;
    template <class CovalentStructure, class UnitSystemTraits>
    std::vector<typename UnitSystemTraits::LJ_12_quantity>               T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_Lennard_Jones_repulsive_constants;
    template <class CovalentStructure, class UnitSystemTraits>
    std::vector<typename UnitSystemTraits::Molar_energy_quantity>          T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_Lennard_Jones_epsilon_constants;

    template <class CovalentStructure, class UnitSystemTraits>
    double                                                                 T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_LJ_scale = 1;

    template <class CovalentStructure, class UnitSystemTraits>
    double                                                                 T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_Coulomb_scale = 1;     

    template <class CovalentStructure, class UnitSystemTraits>
    double                                                                 T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_LJ14_scale = 1;

    template <class CovalentStructure, class UnitSystemTraits>
    double                                                                 T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_Coulomb14_scale = 1;     
    template <class CovalentStructure, class UnitSystemTraits>
    bool
    T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_ignore_1_3_interactions = false;

    //non bonded Coulomb
    template <class CovalentStructure, class UnitSystemTraits>
    std::vector<typename UnitSystemTraits::Charge_quantity>                T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_electrostatic_charges;

  }
}


#endif // POTENTIAL_ENERGY_PARAMETERS_OPTIMAL_HPP
