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

#ifndef _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_STRUCTURE_PARAMETERS_TRAITS_OPTIMAL_HPP_
#define _SBL_CSB_MOLECULAR_POTENTIAL_ENERGY_STRUCTURE_PARAMETERS_TRAITS_OPTIMAL_HPP_

/**
   \file Molecular_potential_energy_structure_parameters_traits_optimal.hpp
   \brief Traits class redefining if necessary covalent structure and parameters types.
   \author Frederic Cazals and Augustin Chevallier and Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> : 


   <b>External Dependency list</b> : 

   \li CGAL

   \li Boost
*/

#include <SBL/CSB/Molecular_covalent_structure_optimal.hpp>
#include <SBL/IO/Potential_energy_parameters_optimal.hpp>
#include <SBL/CSB/Particle_info_traits.hpp>

namespace SBL
{
  namespace CSB
  {

    template<class CovalentStructureBase, class PotentialEnergyParametersBase>
    class T_Molecular_potential_energy_structure_parameters_traits_optimal
    {
    public:

      typedef typename CovalentStructureBase::Particle_info Particle_info;
      
      typedef SBL::CSB::T_Molecular_covalent_structure_optimal<Particle_info> Covalent_structure;

      typedef typename PotentialEnergyParametersBase::Unit_system_traits Unit_system_traits;
      typedef SBL::IO::T_Potential_energy_parameters_optimal
      <Covalent_structure, Unit_system_traits>                           Potential_energy_parameters;

      class Build_structure_parameters
      {
      public:
	void
	operator()(const CovalentStructureBase& C, Covalent_structure& C_opti)
	{
	  Potential_energy_parameters::s_LJ_scale = PotentialEnergyParametersBase::s_fudge_LJ_constant;
	  Potential_energy_parameters::s_LJ14_scale = PotentialEnergyParametersBase::s_fudge_LJ14_constant;
	  Potential_energy_parameters::s_Coulomb_scale = PotentialEnergyParametersBase::s_fudge_QQ_constant;
	  Potential_energy_parameters::s_Coulomb14_scale = PotentialEnergyParametersBase::s_fudge_QQ14_constant;
	  Potential_energy_parameters::s_ignore_1_3_interactions = PotentialEnergyParametersBase::s_ignore_1_3_interactions;

	  //particles
	  std::map<unsigned,unsigned> particle_parameters_map;

	  C_opti.get_particles().resize(C.get_number_of_embedded_particles());

	  for(auto it = C.particles_begin(); it != C.particles_end(); it++){

	
	    //auto LJ6 = PotentialEnergyParametersBase::get_Lennard_Jones_attractive_constant(C,*it);

	    std::ostringstream oss;
	    typename SBL::CSB::T_Particle_info_traits<Particle_info>::Printer()(oss, C.get_graph()[*it]);
	    std::string name_p = oss.str();
	    unsigned i1 = PotentialEnergyParametersBase::s_name_to_index[name_p];
	    int index = -1;
	    if(particle_parameters_map.find(i1) == particle_parameters_map.end()){
	      if(!PotentialEnergyParametersBase::s_Lennard_Jones_sigma_constants.empty())
		{
		  index = Potential_energy_parameters::s_sigma_constants.size();
		  Potential_energy_parameters::s_sigma_constants.push_back(PotentialEnergyParametersBase::s_Lennard_Jones_sigma_constants[i1]);
		}
	      
	      if(!PotentialEnergyParametersBase::s_Lennard_Jones_epsilon_constants.empty())
		{
		  index = Potential_energy_parameters::s_Lennard_Jones_epsilon_constants.size();
		  Potential_energy_parameters::s_Lennard_Jones_epsilon_constants.push_back(PotentialEnergyParametersBase::s_Lennard_Jones_epsilon_constants[i1]);
		}
	      
	      if(!PotentialEnergyParametersBase::s_electrostatic_charges.empty())
		{
		  index = Potential_energy_parameters::s_electrostatic_charges.size();
		  Potential_energy_parameters::s_electrostatic_charges.push_back(PotentialEnergyParametersBase::s_electrostatic_charges[i1]);
		}

	      particle_parameters_map[i1] = index;
	    }
	    C_opti.set_non_bonded_parameters_index(C.get_particle_linearPosition(*it), particle_parameters_map[i1]);	      
            C_opti.get_particles()[C.get_particle_linearPosition(*it)] = C.get_graph()[*it];
            C_opti.get_info_map().insert(std::make_pair(C.get_graph()[*it],C.get_particle_linearPosition(*it)));
	  }

	  //fill 1_4,1_3 and 1_2 arrays
	  C_opti.get_are_12().resize(C_opti.get_particles().size()*C_opti.get_particles().size());
	  C_opti.get_are_13().resize(C_opti.get_particles().size()*C_opti.get_particles().size());
	  C_opti.get_are_14().resize(C_opti.get_particles().size()*C_opti.get_particles().size());
	  for(auto it = C.particles_begin(); it != C.particles_end(); it++){
	    for(auto it2 = it; it2 != C.particles_end(); it2++)
	      if(it != it2)
		{
		  int i1 = C.get_particle_linearPosition(*it);
		  int i2 = C.get_particle_linearPosition(*it2);
		  if(i2 < i1)
		    std::swap(i1, i2);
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
	    typename Covalent_structure::Bond_rep bond_rep;
	    bond_rep.atom_1 = C.get_particle_linearPosition(C.get_particle_rep(b,0));
	    bond_rep.atom_2 = C.get_particle_linearPosition(C.get_particle_rep(b,1));
	    if(bond_rep.atom_2 < bond_rep.atom_1)
	      std::swap(bond_rep.atom_1, bond_rep.atom_2);
	    
	    typename Covalent_structure::Bond_rep bond_mirror_rep = bond_rep;	    
	    std::swap(bond_mirror_rep.atom_1, bond_mirror_rep.atom_2);
	      
	    std::ostringstream oss1;
	    typename SBL::CSB::T_Particle_info_traits<Particle_info>::Printer()(oss1, C.get_graph()[C.get_particle_rep(b,0)]);
	    std::string name_p1 = oss1.str();
	    unsigned i1 = PotentialEnergyParametersBase::s_name_to_index[name_p1];

	    std::ostringstream oss2;
	    typename SBL::CSB::T_Particle_info_traits<Particle_info>::Printer()(oss2, C.get_graph()[C.get_particle_rep(b,1)]);
	    std::string name_p2 = oss2.str();
	    unsigned i2 = PotentialEnergyParametersBase::s_name_to_index[name_p2];

	    std::pair<unsigned,unsigned> b_rep = {i1,i2};
	    std::pair<unsigned,unsigned> b_rep_ = {i2,i1};

	    if(bond_parameters_map.find(b_rep) == bond_parameters_map.end()){

	      //parameters do not exist yet
	      Potential_energy_parameters::s_equilibrium_bond_lengths.push_back(PotentialEnergyParametersBase::get_equilibrium_bond_length(C,b));
	      Potential_energy_parameters::s_bond_length_force_constants.push_back(PotentialEnergyParametersBase::get_bond_length_force_constant(C,b));
	      bond_parameters_map[b_rep] = Potential_energy_parameters::s_equilibrium_bond_lengths.size()-1;
	      bond_parameters_map[b_rep_] = Potential_energy_parameters::s_equilibrium_bond_lengths.size()-1;
	    }

	    bond_rep.parameter_index = bond_parameters_map[b_rep];
	    bond_mirror_rep.parameter_index = bond_parameters_map[b_rep_];

	    C_opti.get_bonds().push_back(bond_rep);
	    C_opti.get_particles_to_bond_map().insert(std::make_pair(bond_rep.atom_1*C.get_number_of_embedded_particles() +  bond_rep.atom_2, bond_rep));
	    C_opti.get_particles_to_bond_map().insert(std::make_pair(bond_rep.atom_2*C.get_number_of_embedded_particles() + bond_rep.atom_1, bond_mirror_rep));
	  }

	  //incident bonds:
	  C_opti.get_incident_bonds().reserve(C.get_number_of_embedded_particles());
	  C_opti.get_incident_bonds().resize(C.get_number_of_embedded_particles());
	  for(auto it_b = C_opti.bonds_begin(); it_b != C_opti.bonds_end(); it_b++){
	    auto b = *it_b;
	    C_opti.get_incident_bonds()[b.atom_1].push_back(b);
	    auto other_b = b;
	    std::swap(other_b.atom_1, other_b.atom_2);
	    C_opti.get_incident_bonds()[other_b.atom_1].push_back(other_b);
	  }


	  //bonds angles
	  std::map<std::tuple<unsigned,unsigned,unsigned>,unsigned> bond_angle_parameters_map;

	  for(auto it_b = C.bond_angles_begin(); it_b != C.bond_angles_end(); it_b++){
	    auto b = *it_b;
	    typename Covalent_structure::Bond_angle_rep bond_rep;
	    bond_rep.atom_1 = C.get_particle_linearPosition(C.get_particle_rep(b,0));
	    bond_rep.atom_2 = C.get_particle_linearPosition(C.get_particle_rep(b,1));
	    bond_rep.atom_3 = C.get_particle_linearPosition(C.get_particle_rep(b,2));
	    typename Covalent_structure::Bond_angle_rep bond_mirror_rep;
	    bond_mirror_rep.atom_1 = C.get_particle_linearPosition(C.get_particle_rep(b,2));
	    bond_mirror_rep.atom_2 = C.get_particle_linearPosition(C.get_particle_rep(b,1));
	    bond_mirror_rep.atom_3 = C.get_particle_linearPosition(C.get_particle_rep(b,0));
	    std::ostringstream oss1;
	    typename SBL::CSB::T_Particle_info_traits<Particle_info>::Printer()(oss1, C.get_graph()[C.get_particle_rep(b,0)]);
	    std::string name_p1 = oss1.str();
	    unsigned i1 = PotentialEnergyParametersBase::s_name_to_index[name_p1];

	    std::ostringstream oss2;
	    typename SBL::CSB::T_Particle_info_traits<Particle_info>::Printer()(oss2, C.get_graph()[C.get_particle_rep(b,1)]);
	    std::string name_p2 = oss2.str();
	    unsigned i2 = PotentialEnergyParametersBase::s_name_to_index[name_p2];

	    std::ostringstream oss3;
	    typename SBL::CSB::T_Particle_info_traits<Particle_info>::Printer()(oss3, C.get_graph()[C.get_particle_rep(b,2)]);
	    std::string name_p3 = oss3.str();
	    unsigned i3 = PotentialEnergyParametersBase::s_name_to_index[name_p3];

	    //std::pair<unsigned,unsigned> b_rep = {i1,i2};
	    //std::pair<unsigned,unsigned> b_rep_ = {i2,i1};

	    std::tuple<unsigned,unsigned,unsigned> b_rep = std::tuple<unsigned,unsigned,unsigned>{i1,i2,i3};
	    std::tuple<unsigned,unsigned,unsigned> b_rep_ = std::tuple<unsigned,unsigned,unsigned>{i3,i2,i1};

	    if(bond_angle_parameters_map.find(b_rep) == bond_angle_parameters_map.end()){

	      //parameters do not exist yet
	      Potential_energy_parameters::s_equilibrium_bond_angles.push_back(PotentialEnergyParametersBase::get_equilibrium_bond_angle(C,b));
	      Potential_energy_parameters::s_bond_angle_force_constants.push_back(PotentialEnergyParametersBase::get_bond_angle_force_constant(C,b));
	      Potential_energy_parameters::s_Urey_Bradley_equilibrium_constants.push_back(PotentialEnergyParametersBase::get_equilibrium_Urey_Bradley(C,b));
	      Potential_energy_parameters::s_Urey_Bradley_force_constants.push_back(PotentialEnergyParametersBase::get_Urey_Bradley_force_constant(C,b));
	      bond_angle_parameters_map[b_rep] = Potential_energy_parameters::s_equilibrium_bond_angles.size()-1;
	      bond_angle_parameters_map[b_rep_] = Potential_energy_parameters::s_equilibrium_bond_angles.size()-1;
	    }

	    bond_rep.parameter_index = bond_angle_parameters_map[b_rep];
	    bond_mirror_rep.parameter_index = bond_angle_parameters_map[b_rep_];

	    C_opti.get_bond_angles().push_back(bond_rep);
	    C_opti.get_bonds_to_bond_angle_map().insert(std::make_pair(bond_rep.atom_1*C.get_number_of_embedded_particles()*C.get_number_of_embedded_particles() + bond_rep.atom_2*C.get_number_of_embedded_particles() + bond_rep.atom_3, bond_rep));
	    C_opti.get_bonds_to_bond_angle_map().insert(std::make_pair(bond_mirror_rep.atom_1*C.get_number_of_embedded_particles()*C.get_number_of_embedded_particles() + bond_mirror_rep.atom_2*C.get_number_of_embedded_particles() + bond_mirror_rep.atom_3, bond_mirror_rep));
	  }

	  //torsion angles
	  std::map<std::tuple<unsigned,unsigned,unsigned,unsigned>,unsigned> torsion_angle_parameters_map;

	  for(auto it_b = C.dihedral_angles_begin(); it_b != C.dihedral_angles_end(); it_b++){
	    auto b = *it_b;
	    typename Covalent_structure::Torsion_angle_rep torsion_rep;
	    torsion_rep.atom_1 = C.get_particle_linearPosition(C.get_particle_rep(b,0));
	    torsion_rep.atom_2 = C.get_particle_linearPosition(C.get_particle_rep(b,1));
	    torsion_rep.atom_3 = C.get_particle_linearPosition(C.get_particle_rep(b,2));
	    torsion_rep.atom_4 = C.get_particle_linearPosition(C.get_particle_rep(b,3));

	    std::ostringstream oss1;
	    typename SBL::CSB::T_Particle_info_traits<Particle_info>::Printer()(oss1, C.get_graph()[C.get_particle_rep(b,0)]);
	    std::string name_p1 = oss1.str();
	    unsigned i1 = PotentialEnergyParametersBase::s_name_to_index[name_p1];

	    std::ostringstream oss2;
	    typename SBL::CSB::T_Particle_info_traits<Particle_info>::Printer()(oss2, C.get_graph()[C.get_particle_rep(b,1)]);
	    std::string name_p2 = oss2.str();
	    unsigned i2 = PotentialEnergyParametersBase::s_name_to_index[name_p2];

	    std::ostringstream oss3;
	    typename SBL::CSB::T_Particle_info_traits<Particle_info>::Printer()(oss3, C.get_graph()[C.get_particle_rep(b,2)]);
	    std::string name_p3 = oss3.str();
	    unsigned i3 = PotentialEnergyParametersBase::s_name_to_index[name_p3];

	    std::ostringstream oss4;
	    typename SBL::CSB::T_Particle_info_traits<Particle_info>::Printer()(oss4, C.get_graph()[C.get_particle_rep(b,3)]);
	    std::string name_p4 = oss4.str();
	    unsigned i4 = PotentialEnergyParametersBase::s_name_to_index[name_p4];


	    //std::pair<unsigned,unsigned> b_rep = {i1,i2};
	    //std::pair<unsigned,unsigned> b_rep_ = {i2,i1};

	    std::tuple<unsigned,unsigned,unsigned,unsigned> t_rep = std::tuple<unsigned,unsigned,unsigned,unsigned>{i1,i2,i3,i4};

	    if(torsion_angle_parameters_map.find(t_rep) == torsion_angle_parameters_map.end()){

	      torsion_angle_parameters_map[t_rep] = Potential_energy_parameters::s_torsion_angle_parameters.size();
	      for(unsigned i = 0 ; i < PotentialEnergyParametersBase::get_torsion_angle_number_of_periods(C,b); i++){
		Potential_energy_parameters::s_torsion_angle_parameters.push_back(PotentialEnergyParametersBase::get_torsion_angle_parameters(C,b,i));
	      }
	      //parameters do not exist yet
	      //Potential_energy_parameters::s_equilibrium_bond_angles.push_back(PotentialEnergyParametersBase::get_equilibrium_bond_angle(C,b));
	      //Potential_energy_parameters::s_bond_angle_force_constants.push_back(PotentialEnergyParametersBase::get_bond_angle_force_constant(C,b));
	      //bond_angle_parameters_map[b_rep] = Potential_energy_parameters::s_equilibrium_bond_angles.size()-1;

	    }

	    torsion_rep.parameter_index = torsion_angle_parameters_map[t_rep];
	    torsion_rep.number_of_periods = PotentialEnergyParametersBase::get_torsion_angle_number_of_periods(C,b);

	    C_opti.get_proper_angles().push_back(torsion_rep);
            std::size_t map_index_1 = torsion_rep.atom_1*C.get_number_of_embedded_particles()*C.get_number_of_embedded_particles()*C.get_number_of_embedded_particles()
                    + torsion_rep.atom_2*C.get_number_of_embedded_particles()*C.get_number_of_embedded_particles()
                    + torsion_rep.atom_3*C.get_number_of_embedded_particles()
                    + torsion_rep.atom_4;
            C_opti.get_bonds_to_proper_angle_map().insert(std::make_pair(map_index_1, torsion_rep));
            //No miror for torsion angle: signs depends on order?

	  }

	  //improper angles
	  std::map<std::tuple<unsigned,unsigned,unsigned,unsigned>,unsigned> improper_angle_parameters_map;

	  for(auto it_b = C.improper_angles_begin(); it_b != C.improper_angles_end(); it_b++){
	    auto b = *it_b;
	    typename Covalent_structure::Torsion_angle_rep torsion_rep;
	    torsion_rep.atom_1 = C.get_particle_linearPosition(C.get_particle_rep(b,0));
	    torsion_rep.atom_2 = C.get_particle_linearPosition(C.get_particle_rep(b,1));
	    torsion_rep.atom_3 = C.get_particle_linearPosition(C.get_particle_rep(b,2));
	    torsion_rep.atom_4 = C.get_particle_linearPosition(C.get_particle_rep(b,3));

	    std::ostringstream oss1;
	    typename SBL::CSB::T_Particle_info_traits<Particle_info>::Printer()(oss1, C.get_graph()[C.get_particle_rep(b,0)]);
	    std::string name_p1 = oss1.str();
	    unsigned i1 = PotentialEnergyParametersBase::s_name_to_index[name_p1];

	    std::ostringstream oss2;
	    typename SBL::CSB::T_Particle_info_traits<Particle_info>::Printer()(oss2, C.get_graph()[C.get_particle_rep(b,1)]);
	    std::string name_p2 = oss2.str();
	    unsigned i2 = PotentialEnergyParametersBase::s_name_to_index[name_p2];

	    std::ostringstream oss3;
	    typename SBL::CSB::T_Particle_info_traits<Particle_info>::Printer()(oss3, C.get_graph()[C.get_particle_rep(b,2)]);
	    std::string name_p3 = oss3.str();
	    unsigned i3 = PotentialEnergyParametersBase::s_name_to_index[name_p3];

	    std::ostringstream oss4;
	    typename SBL::CSB::T_Particle_info_traits<Particle_info>::Printer()(oss4, C.get_graph()[C.get_particle_rep(b,3)]);
	    std::string name_p4 = oss4.str();
	    unsigned i4 = PotentialEnergyParametersBase::s_name_to_index[name_p4];



	    std::tuple<unsigned,unsigned,unsigned,unsigned> t_rep = std::tuple<unsigned,unsigned,unsigned,unsigned>{i1,i2,i3,i4};

	    if(improper_angle_parameters_map.find(t_rep) == improper_angle_parameters_map.end()){
	      improper_angle_parameters_map[t_rep] = Potential_energy_parameters::s_improper_angle_parameters.size();
	      Potential_energy_parameters::s_improper_angle_parameters.push_back(PotentialEnergyParametersBase::get_improper_angle_parameters(C,b));
	    }

	    torsion_rep.parameter_index = improper_angle_parameters_map[t_rep];
	    torsion_rep.number_of_periods = 1;

	    C_opti.get_improper_angles().push_back(torsion_rep);
            std::size_t map_index_1 = torsion_rep.atom_1*C.get_number_of_embedded_particles()*C.get_number_of_embedded_particles()*C.get_number_of_embedded_particles()
                    + torsion_rep.atom_2*C.get_number_of_embedded_particles()*C.get_number_of_embedded_particles()
                    + torsion_rep.atom_3*C.get_number_of_embedded_particles()
                    + torsion_rep.atom_4;
            C_opti.get_bonds_to_improper_angle_map().insert(std::make_pair(map_index_1, torsion_rep));
	  }


	  //Secondary structure in linear structure (BLN case)	  
	  Potential_energy_parameters::s_secondary_structure = PotentialEnergyParametersBase::s_secondary_structure;
	  Potential_energy_parameters::s_dihedral_coefficients.reserve(4*PotentialEnergyParametersBase::s_dihedral_coefficients.size());
	  Potential_energy_parameters::s_dihedral_coefficients.resize(4*PotentialEnergyParametersBase::s_dihedral_coefficients.size(), 0);
	  for(std::size_t i = 0; i < PotentialEnergyParametersBase::s_dihedral_coefficients.size(); i++)
	    for(std::size_t j = 0; j < 4; j++)
	      Potential_energy_parameters::s_dihedral_coefficients[4*i + j] = PotentialEnergyParametersBase::s_dihedral_coefficients[i][j];

	  //Get connected components, i.e molecules.
	  std::vector<typename CovalentStructureBase::Particle_rep> mols;
	  C.get_molecules(std::back_inserter(mols));
	  C_opti.get_molecule_vec().resize(C.get_number_of_embedded_particles(), 0);
	  C_opti.get_molecule_vec().reserve(C.get_number_of_embedded_particles());
	  for(std::size_t i = 0; i < mols.size(); i++)
	    {
	      C_opti.get_molecules_vec().push_back(C.get_particle_linearPosition(mols[i]));
	      std::vector<typename CovalentStructureBase::Particle_rep> mol;
	      C.get_particles_in_molecule(mols[i], std::back_inserter(mol));
	      for(std::size_t j = 0; j < mol.size(); j++)
		C_opti.get_molecule_vec()[C.get_particle_linearPosition(mol[j])] = C_opti.get_molecules_vec().back();
	    }
	  

	  
	  
	  //Make this map iff the original maps are full:
	  if(PotentialEnergyParametersBase::s_Lennard_Jones_attractive_constants.size() != 0 ||
	     PotentialEnergyParametersBase::s_Lennard_Jones_repulsive_constants.size() != 0)
	    {
	      std::size_t n = C.get_number_of_embedded_particles();
	      Potential_energy_parameters::s_Lennard_Jones_attractive_constants.reserve(n*n);
	      Potential_energy_parameters::s_Lennard_Jones_attractive_constants.resize(n*n, 0);
	      Potential_energy_parameters::s_Lennard_Jones_repulsive_constants.reserve(n*n);
	      Potential_energy_parameters::s_Lennard_Jones_repulsive_constants.resize(n*n, 0);
	      for(auto it = C.particles_begin(); it != C.particles_end(); it++)
		{
		  auto jt = it; jt++;
		  for(; jt != C.particles_end(); jt++)
		    {
		      std::size_t p = C.get_particle_linearPosition(*it);
		      std::size_t q = C.get_particle_linearPosition(*jt);
		      Potential_energy_parameters::s_Lennard_Jones_attractive_constants[p*n + q] = PotentialEnergyParametersBase::get_Lennard_Jones_attractive_constant(C, *it, *jt);
		      Potential_energy_parameters::s_Lennard_Jones_attractive_constants[q*n + p] = Potential_energy_parameters::s_Lennard_Jones_attractive_constants[p*n + q];
		      Potential_energy_parameters::s_Lennard_Jones_repulsive_constants[p*n + q] = PotentialEnergyParametersBase::get_Lennard_Jones_repulsive_constant(C, *it, *jt);
		      Potential_energy_parameters::s_Lennard_Jones_repulsive_constants[q*n + p] = Potential_energy_parameters::s_Lennard_Jones_repulsive_constants[p*n + q];
		    }
		}
	    }

	  
	}

	
      };
      

    };

  }//end namespace CSB
  
}//end namespace SBL


#endif
