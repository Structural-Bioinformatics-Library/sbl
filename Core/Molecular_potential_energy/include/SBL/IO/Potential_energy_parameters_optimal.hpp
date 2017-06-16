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
#include <SBL/CSB/Molecular_covalent_structure_optimal.hpp>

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

      //TODO: Urey Bradley

      //torsion angles constants
      //static std::vector<typename UnitSystemTraits::Angle_quantity>                 s_equilibrium_torsion_angles;
      //static std::vector<typename UnitSystemTraits::Molar_energy_quantity>          s_torsion_angle_force_constants;
      //static std::vector<unsigned int>                                              s_torsion_angle_periods;
      static std::vector<std::tuple<unsigned,typename UnitSystemTraits::Angle_quantity,typename UnitSystemTraits::Molar_energy_quantity>> s_torsion_angle_parameters;

      //TODO impropers constants

      //non bonded LJ constants
      static std::vector<typename UnitSystemTraits::Length_quantity>                  s_sigma_constants;
      //static std::vector<typename UnitSystemTraits::LJ_12_quantity>                 s_LJ_12_constants;
      static std::vector<typename UnitSystemTraits::Molar_energy_quantity>          s_Lennard_Jones_epsilon_constants;
      static double                                                                 s_LJ14_scale;
      static double                                                                 s_Coulomb_scale;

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
      /*static inline typename UnitSystemTraits::Length_quantity get_equilibrium_Urey_Bradley(const CovalentStructure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r);

      //
      static inline typename UnitSystemTraits::Bond_force_constant_quantity get_Urey_Bradley_force_constant(const CovalentStructure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r);*/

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

      //For improper angle potential energy calculations
      /*static inline typename UnitSystemTraits::Angle_quantity get_equilibrium_improper_angle(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t);

	static inline typename UnitSystemTraits::Angle_force_constant_quantity get_improper_angle_force_constant(const CovalentStructure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t);*/

      /*static inline unsigned get_cmap_resolution(const CovalentStructure& C, const Particle_rep& p1, const Particle_rep& p2, const Particle_rep& p3, const Particle_rep& p4, const Particle_rep& q1, const Particle_rep& q2, const Particle_rep& q3, const Particle_rep& q4);

	static inline const CMap_coefficients_map* get_cmap_coefficients(const CovalentStructure& C, const Particle_rep& p1, const Particle_rep& p2, const Particle_rep& p3, const Particle_rep& p4, const Particle_rep& q1, const Particle_rep& q2, const Particle_rep& q3, const Particle_rep& q4);*/


      //Defines the four coefficients for each secondary structure
      //element.
      //static inline typename UnitSystemTraits::Molar_energy_quantity get_dihedral_coefficient(const CovalentStructure& C, const Particle_rep& p, unsigned i);

      //For vdW potential energy calculations
      static inline typename UnitSystemTraits::LJ_6_quantity  get_Lennard_Jones_attractive_constant(const CovalentStructure& C, const Particle_rep& p, const Particle_rep& q){
      if(Self::s_ignore_1_3_interactions && C.are_1_3(p, q))
	return 0;
      
        typename UnitSystemTraits::Length_quantity v = 0.5 * ( s_sigma_constants[C.get_non_bonded_parameters_index(p)] + s_sigma_constants[C.get_non_bonded_parameters_index(q)] );
        auto v2 = v*v;
        return -4.*v2*v2*v2;

      }

      static inline typename UnitSystemTraits::LJ_12_quantity  get_Lennard_Jones_repulsive_constant(const CovalentStructure& C, const Particle_rep& p, const Particle_rep& q){
      if(Self::s_ignore_1_3_interactions && C.are_1_3(p, q))
	return 0;
        typename UnitSystemTraits::Length_quantity v = 0.5 * ( s_sigma_constants[C.get_non_bonded_parameters_index(p)] + s_sigma_constants[C.get_non_bonded_parameters_index(q)] );
        auto v2 = v*v;
        typename UnitSystemTraits::LJ_6_quantity v6 = v2*v2*v2;
        typename UnitSystemTraits::LJ_12_quantity v12 = 4.*v6*v6;
        return v12;
      }

      static inline typename UnitSystemTraits::Molar_energy_quantity get_Lennard_Jones_epsilon_constant(const CovalentStructure& C, const Particle_rep& p, const Particle_rep& q){
      if(Self::s_ignore_1_3_interactions && C.are_1_3(p, q))
	return 0;
	auto eps = boost::units::sqrt(s_Lennard_Jones_epsilon_constants[C.get_non_bonded_parameters_index(p)] * s_Lennard_Jones_epsilon_constants[C.get_non_bonded_parameters_index(q)]);

	if(C.are_1_4(p,q)){
	  eps *= s_LJ14_scale;
	}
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
          eps /= Self::s_Coulomb_scale;
        return eps;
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

    //TODO: Urey Bradley

    //torsion angles constants
    template <class CovalentStructure, class UnitSystemTraits>
    std::vector<std::tuple<unsigned,typename UnitSystemTraits::Angle_quantity,typename UnitSystemTraits::Molar_energy_quantity>> T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_torsion_angle_parameters;


    //TODO impropers constants

    //non bonded LJ constants
    template <class CovalentStructure, class UnitSystemTraits>
    std::vector<typename UnitSystemTraits::Length_quantity>                T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_sigma_constants;
    //static std::vector<typename UnitSystemTraits::LJ_12_quantity>                 s_LJ_12_constants;
    template <class CovalentStructure, class UnitSystemTraits>
    std::vector<typename UnitSystemTraits::Molar_energy_quantity>          T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_Lennard_Jones_epsilon_constants;

    template <class CovalentStructure, class UnitSystemTraits>
    double                                                                 T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_LJ14_scale = 0;

    template <class CovalentStructure, class UnitSystemTraits>
    double                                                                 T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_Coulomb_scale = 0;     
    template <class CovalentStructure, class UnitSystemTraits>
    bool
    T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_ignore_1_3_interactions = false;

    //non bonded Coulomb
    template <class CovalentStructure, class UnitSystemTraits>
    std::vector<typename UnitSystemTraits::Charge_quantity>                T_Potential_energy_parameters_optimal<CovalentStructure, UnitSystemTraits>::s_electrostatic_charges;

    template <class CovalentStructure,class EnergyParameters>
    std::pair<SBL::CSB::T_Molecular_covalent_structure_optimal<typename CovalentStructure::Particle_info>,
	      T_Potential_energy_parameters_optimal<SBL::CSB::T_Molecular_covalent_structure_optimal<typename CovalentStructure::Particle_info>,
						    typename EnergyParameters::Unit_system_traits> >
      build_optimal_structures(CovalentStructure C, EnergyParameters Ep){

      SBL::CSB::T_Molecular_covalent_structure_optimal<typename CovalentStructure::Particle_info> C_opti;
      T_Potential_energy_parameters_optimal<SBL::CSB::T_Molecular_covalent_structure_optimal<typename CovalentStructure::Particle_info>, typename EnergyParameters::Unit_system_traits> Ep_opti;

      Ep_opti.s_LJ14_scale = Ep.s_fudge_LJ14_constant;
      Ep_opti.s_Coulomb_scale = Ep.s_fudge_QQ14_constant;
      Ep_opti.s_ignore_1_3_interactions = Ep.s_ignore_1_3_interactions;

      //particles
      std::map<unsigned,unsigned> particle_parameters_map;

      C_opti.get_particles().resize(C.get_number_of_modeled_particles());

      for(auto it = C.particles_begin(); it != C.particles_end(); it++){

	
        //auto LJ6 = Ep.get_Lennard_Jones_attractive_constant(C,*it);

        std::ostringstream oss;
        oss << C.get_graph()[*it];
        std::string name_p = oss.str();
        unsigned i1 = Ep.s_name_to_index[name_p];
        if(particle_parameters_map.find(i1) == particle_parameters_map.end()){

	  Ep_opti.s_sigma_constants.push_back(Ep.s_Lennard_Jones_sigma_constants[i1]);
	  Ep_opti.s_Lennard_Jones_epsilon_constants.push_back(Ep.s_Lennard_Jones_epsilon_constants[i1]);
	  Ep_opti.s_electrostatic_charges.push_back(Ep.s_electrostatic_charges[i1]);
	  //Ep_opti.s_dielectric_constants.push_back(Ep.s_dielectric_constants[i1]);
	  particle_parameters_map[i1] = Ep_opti.s_sigma_constants.size() -1;
        }
	C_opti.set_non_bonded_parameters_index(C.get_model_position(*it), particle_parameters_map[i1]);
	C_opti.get_particles()[C.get_model_position(*it)] = C.get_graph()[*it];
      }

      //fill 1_4,1_3 and 1_2 arrays
      C_opti.get_are_12().resize(C_opti.get_particles().size()*C_opti.get_particles().size());
      C_opti.get_are_13().resize(C_opti.get_particles().size()*C_opti.get_particles().size());
      C_opti.get_are_14().resize(C_opti.get_particles().size()*C_opti.get_particles().size());
      for(auto it = C.particles_begin(); it != C.particles_end(); it++){
        for(auto it2 = C.particles_begin(); it2 != C.particles_end(); it2++){
	  int i1 = C.get_model_position(*it);
	  int i2 = C.get_model_position(*it2);
	  int pos = i1 * C_opti.get_particles().size() + i2;
	  C_opti.get_are_12()[pos] = C.are_1_2(*it,*it2);
	  C_opti.get_are_13()[pos] = C.are_1_3(*it,*it2);
	  C_opti.get_are_14()[pos] = C.are_1_4(*it,*it2);
        }
      }


      //bonds
      std::map<std::pair<unsigned,unsigned>,unsigned> bond_parameters_map;

      for(auto it_b = C.bonds_begin(); it_b != C.bonds_end(); it_b++){

        auto b = *it_b;
	typename SBL::CSB::T_Molecular_covalent_structure_optimal<typename CovalentStructure::Particle_info>::Bond_rep bond_rep;
        bond_rep.atom_1 = C.get_model_position(C.get_particle_rep(b,0));
        bond_rep.atom_2 = C.get_model_position(C.get_particle_rep(b,1));

        std::ostringstream oss1;
        oss1 << C.get_graph()[C.get_particle_rep(b,0)];
        std::string name_p1 = oss1.str();
        unsigned i1 = Ep.s_name_to_index[name_p1];

        std::ostringstream oss2;
        oss2 << C.get_graph()[C.get_particle_rep(b,1)];
        std::string name_p2 = oss2.str();
        unsigned i2 = Ep.s_name_to_index[name_p2];

        std::pair<unsigned,unsigned> b_rep = {i1,i2};
        std::pair<unsigned,unsigned> b_rep_ = {i2,i1};

        if(bond_parameters_map.find(b_rep) == bond_parameters_map.end()){

	  //parameters do not exist yet
	  Ep_opti.s_equilibrium_bond_lengths.push_back(Ep.get_equilibrium_bond_length(C,b));
	  Ep_opti.s_bond_length_force_constants.push_back(Ep.get_bond_length_force_constant(C,b));
	  bond_parameters_map[b_rep] = Ep_opti.s_equilibrium_bond_lengths.size()-1;
	  bond_parameters_map[b_rep_] = Ep_opti.s_equilibrium_bond_lengths.size()-1;
        }

        bond_rep.parameter_index = bond_parameters_map[b_rep];

        C_opti.get_bonds().push_back(bond_rep);
      }


      //bonds angles
      std::map<std::tuple<unsigned,unsigned,unsigned>,unsigned> bond_angle_parameters_map;

      for(auto it_b = C.bond_angles_begin(); it_b != C.bond_angles_end(); it_b++){
        auto b = *it_b;
        typename SBL::CSB::T_Molecular_covalent_structure_optimal<typename CovalentStructure::Particle_info>::Bond_angle_rep bond_rep;
        bond_rep.atom_1 = C.get_model_position(C.get_particle_rep(b,0));
        bond_rep.atom_2 = C.get_model_position(C.get_particle_rep(b,1));
        bond_rep.atom_3 = C.get_model_position(C.get_particle_rep(b,2));

        std::ostringstream oss1;
        oss1 << C.get_graph()[C.get_particle_rep(b,0)];
        std::string name_p1 = oss1.str();
        unsigned i1 = Ep.s_name_to_index[name_p1];

        std::ostringstream oss2;
        oss2 << C.get_graph()[C.get_particle_rep(b,1)];
        std::string name_p2 = oss2.str();
        unsigned i2 = Ep.s_name_to_index[name_p2];

        std::ostringstream oss3;
        oss3 << C.get_graph()[C.get_particle_rep(b,2)];
        std::string name_p3 = oss3.str();
        unsigned i3 = Ep.s_name_to_index[name_p3];

        //std::pair<unsigned,unsigned> b_rep = {i1,i2};
        //std::pair<unsigned,unsigned> b_rep_ = {i2,i1};

        std::tuple<unsigned,unsigned,unsigned> b_rep = std::tuple<unsigned,unsigned,unsigned>{i1,i2,i3};

        if(bond_angle_parameters_map.find(b_rep) == bond_angle_parameters_map.end()){

	  //parameters do not exist yet
	  Ep_opti.s_equilibrium_bond_angles.push_back(Ep.get_equilibrium_bond_angle(C,b));
	  Ep_opti.s_bond_angle_force_constants.push_back(Ep.get_bond_angle_force_constant(C,b));
	  bond_angle_parameters_map[b_rep] = Ep_opti.s_equilibrium_bond_angles.size()-1;
        }

        bond_rep.parameter_index = bond_angle_parameters_map[b_rep];

        C_opti.get_bond_angles().push_back(bond_rep);
      }

      //torsion angles
      std::map<std::tuple<unsigned,unsigned,unsigned,unsigned>,unsigned> torsion_angle_parameters_map;

      for(auto it_b = C.dihedral_angles_begin(); it_b != C.dihedral_angles_end(); it_b++){
        auto b = *it_b;
	typename SBL::CSB::T_Molecular_covalent_structure_optimal<typename CovalentStructure::Particle_info>::Torsion_angle_rep torsion_rep;
        torsion_rep.atom_1 = C.get_model_position(C.get_particle_rep(b,0));
        torsion_rep.atom_2 = C.get_model_position(C.get_particle_rep(b,1));
        torsion_rep.atom_3 = C.get_model_position(C.get_particle_rep(b,2));
        torsion_rep.atom_4 = C.get_model_position(C.get_particle_rep(b,3));

        std::ostringstream oss1;
        oss1 << C.get_graph()[C.get_particle_rep(b,0)];
        std::string name_p1 = oss1.str();
        unsigned i1 = Ep.s_name_to_index[name_p1];

        std::ostringstream oss2;
        oss2 << C.get_graph()[C.get_particle_rep(b,1)];
        std::string name_p2 = oss2.str();
        unsigned i2 = Ep.s_name_to_index[name_p2];

        std::ostringstream oss3;
        oss3 << C.get_graph()[C.get_particle_rep(b,2)];
        std::string name_p3 = oss3.str();
        unsigned i3 = Ep.s_name_to_index[name_p3];

        std::ostringstream oss4;
        oss4 << C.get_graph()[C.get_particle_rep(b,3)];
        std::string name_p4 = oss4.str();
        unsigned i4 = Ep.s_name_to_index[name_p4];


        //std::pair<unsigned,unsigned> b_rep = {i1,i2};
        //std::pair<unsigned,unsigned> b_rep_ = {i2,i1};

        std::tuple<unsigned,unsigned,unsigned,unsigned> t_rep = std::tuple<unsigned,unsigned,unsigned,unsigned>{i1,i2,i3,i4};

        if(torsion_angle_parameters_map.find(t_rep) == torsion_angle_parameters_map.end()){

	  torsion_angle_parameters_map[t_rep] = Ep_opti.s_torsion_angle_parameters.size();
	  for(unsigned i = 0 ; i < Ep.get_torsion_angle_number_of_periods(C,b); i++){
	    Ep_opti.s_torsion_angle_parameters.push_back(Ep.get_torsion_angle_parameters(C,b,i));
	  }
	  //parameters do not exist yet
	  //Ep_opti.s_equilibrium_bond_angles.push_back(Ep.get_equilibrium_bond_angle(C,b));
	  //Ep_opti.s_bond_angle_force_constants.push_back(Ep.get_bond_angle_force_constant(C,b));
	  //bond_angle_parameters_map[b_rep] = Ep_opti.s_equilibrium_bond_angles.size()-1;

        }

        torsion_rep.parameter_index = torsion_angle_parameters_map[t_rep];
        torsion_rep.number_of_periods = Ep.get_torsion_angle_number_of_periods(C,b);

        C_opti.get_proper_angles().push_back(torsion_rep);
      }

      return std::make_pair(C_opti,Ep_opti);

    }



  }
}


#endif // POTENTIAL_ENERGY_PARAMETERS_OPTIMAL_HPP
