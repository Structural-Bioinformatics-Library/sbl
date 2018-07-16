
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

#ifndef _SBL_IO_POTENTIAL_ENERGY_PARAMETERS_HPP_
#define _SBL_IO_POTENTIAL_ENERGY_PARAMETERS_HPP_

/**
   \file Potential_energy_parameters.hpp
   \brief Representation of force field parameters for potential energy calculations.
   \author Frederic Cazals and Tom Dreyfus
   \details
   <b>Namespace</b>: CSB\n

   <b>Dependency level</b>: 1\n
 
   <b>Dependency list</b> : 


   <b>External Dependency list</b> : 

   \li CGAL

   \li Boost
*/

#ifndef _SBL_IO_LOADER_BASE_HPP_
#include <SBL/IO/Loader_base.hpp>
#endif

#ifndef _SBL_CADS_DIRECTED_ACYCLIC_GRAPH_WITH_LAYERS_HPP_
#include <SBL/CADS/Directed_acyclic_graph_with_layers.hpp>
#endif

#ifndef _SBL_CSB_PARTICLE_INFO_TRAITS_HPP_
#include <SBL/CSB/Particle_info_traits.hpp>
#endif

#ifndef _BOOST_REGEX_HPP_
#define _BOOST_REGEX_HPP_
#include <boost/regex.hpp>
#endif

#ifndef _RAPIDXML_H_
#define _RAPIDXML_H_
#include <rapidxml.h>
#endif

#ifndef _RAPIDXML_UTILS_H_
#define _RAPIDXML_UTILS_H_
#include <rapidxml_utils.h>
#endif

//Used for reading rational numbers from file
#ifndef _CGAL_GMPQ_H_
#define _CGAL_GMPQ_H_
#include <CGAL/Gmpq.h>
#endif
#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif
#ifndef _STL_SSTREAM_
#define _STL_SSTREAM_
#include <sstream>
#endif

namespace SBL
{
  namespace IO
  {

    //List of classes
    template <class CovalentStructure>
    class T_Get_particle_name_default;
    
    template <class CovalentStructure, class UnitSystemTraits, class GetParticleName, class FT>
    class T_Potential_energy_parameters;
    
    template <class CovalentStructure>
    class T_Get_particle_name_default
    {
    public:
      std::string operator()(const CovalentStructure& C, typename CovalentStructure::Particle_rep p)const
      {
	std::ostringstream oss;
        typename SBL::CSB::T_Particle_info_traits<typename CovalentStructure::Particle_info>::Printer()(oss, C.get_graph()[p]);
	return oss.str();
      }
    };

    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName = T_Get_particle_name_default<CovalentStructure>, class FT = double>
    class T_Potential_energy_parameters : public SBL::IO::Loader_base
    {

    public:

      typedef T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>     Self;

      typedef SBL::IO::Loader_base                                     Base;

      class Str_equal
      {
      public:
	inline bool operator()(const std::string& s1, const std::string& s2)const{return s1.compare(s2) == 0;}
      };

      typedef CovalentStructure                                        Covalent_structure;

      typedef UnitSystemTraits                                         Unit_system_traits;

      typedef typename CovalentStructure::Particle_rep                 Particle_rep;
      
      typedef std::map<unsigned, std::string>              Index_to_type_map;
      
      typedef std::map<std::string, unsigned>              Name_to_index_map;

      ////////////////////////////////////////////////////////////////
      
      typedef std::map<std::string, typename UnitSystemTraits::Length_quantity>                Unary_length_map;
      
      typedef std::map<std::string, Unary_length_map>      Binary_length_map;
      
      typedef std::map<std::string, Binary_length_map>     Ternary_length_map;
      
      typedef std::map<unsigned, typename UnitSystemTraits::Length_quantity>                   Unary_length_nonbonded_map;
      
      typedef std::map<std::string, typename UnitSystemTraits::LJ_6_quantity>              Unary_attractive_map;
      
      typedef std::map<std::string, Unary_attractive_map>  Binary_attractive_map;
      
      typedef std::map<std::string, typename UnitSystemTraits::LJ_12_quantity>              Unary_repulsive_map;
      
      typedef std::map<std::string, Unary_repulsive_map>  Binary_repulsive_map;
      
      ////////////////////////////////////////////////////////////////
      
      typedef std::map<std::string, typename UnitSystemTraits::Bond_force_constant_quantity>                      Unary_length_energy_constant_map;
      
      typedef std::map<std::string, Unary_length_energy_constant_map>            Binary_length_energy_constant_map;
      
      typedef std::map<std::string, Binary_length_energy_constant_map>           Ternary_length_energy_constant_map;
      
      ////////////////////////////////////////////////////////////////

      typedef std::map<std::string, typename UnitSystemTraits::Angle_quantity>                      Unary_angle_map;
      
      typedef std::map<std::string, Unary_angle_map>            Binary_angle_map;
      
      typedef std::map<std::string, Binary_angle_map>           Ternary_angle_map;
      
      typedef std::map<unsigned, typename UnitSystemTraits::Angle_quantity>                          Unary_torsion_angle_map;
      
      typedef std::map<std::string, Unary_torsion_angle_map>     Binary_torsion_angle_map;
      
      typedef std::map<std::string, Binary_torsion_angle_map>    Ternary_torsion_angle_map;
      
      typedef std::map<std::string, Ternary_torsion_angle_map>   Quaternary_torsion_angle_map;
      
      typedef std::map<std::string, Quaternary_torsion_angle_map>Quinternary_torsion_angle_map;
      
      ////////////////////////////////////////////////////////////////
      
      typedef std::map<std::string, typename UnitSystemTraits::Angle_force_constant_quantity>                      Unary_angle_energy_map;
      
      typedef std::map<std::string, Unary_angle_energy_map>            Binary_angle_energy_map;
      
      typedef std::map<std::string, Binary_angle_energy_map>           Ternary_angle_energy_map;
      
      typedef std::map<unsigned, typename UnitSystemTraits::Angle_force_constant_quantity>                          Unary_torsion_angle_energy_map;
      
      typedef std::map<std::string, Unary_torsion_angle_energy_map>     Binary_torsion_angle_energy_map;
      
      typedef std::map<std::string, Binary_torsion_angle_energy_map>    Ternary_torsion_angle_energy_map;
      
      typedef std::map<std::string, Ternary_torsion_angle_energy_map>   Quaternary_torsion_angle_energy_map;
      
      typedef std::map<std::string, Quaternary_torsion_angle_energy_map>Quinternary_torsion_angle_energy_map;
      
      ////////////////////////////////////////////////////////////////
      
      typedef std::map<unsigned, typename UnitSystemTraits::Charge_quantity>          Unary_charge_map;
      
      ////////////////////////////////////////////////////////////////
      
      typedef std::map<unsigned, typename UnitSystemTraits::Molar_energy_quantity>                       Unary_energy_nonbonded_map;
      
      typedef std::map<unsigned, typename UnitSystemTraits::Molar_energy_quantity>                          Unary_torsion_energy_map;
      
      typedef std::map<std::string, Unary_torsion_energy_map>     Binary_torsion_energy_map;
      
      typedef std::map<std::string, Binary_torsion_energy_map>    Ternary_torsion_energy_map;
      
      typedef std::map<std::string, Ternary_torsion_energy_map>   Quaternary_torsion_energy_map;
      
      typedef std::map<std::string, Quaternary_torsion_energy_map>Quinternary_torsion_energy_map;

      ////////////////////////////////////////////////////////////////
      
      typedef std::vector<typename UnitSystemTraits::Molar_energy_quantity>                                 Unary_coefficients_parameters_map;
      
      typedef std::vector<Unary_coefficients_parameters_map>  Binary_coefficients_parameters_map;
      
      typedef std::map<FT, std::map<FT, FT> >                         CMap_coefficients_map;
      
      typedef std::map<std::string, CMap_coefficients_map>            CMap_coefficients_map_1;
      
      typedef std::map<std::string, CMap_coefficients_map_1>          CMap_coefficients_map_2;
      
      typedef std::map<std::string, CMap_coefficients_map_2>          CMap_coefficients_map_3;
      
      typedef std::map<std::string, CMap_coefficients_map_3>          CMap_coefficients_map_4;
      
      typedef std::map<std::string, CMap_coefficients_map_4>          CMap_coefficients_map_5;
      
      typedef std::map<std::string, CMap_coefficients_map_5>          CMap_coefficients_map_6;
      
      typedef std::map<std::string, CMap_coefficients_map_6>          CMap_coefficients_map_7;
      
      typedef std::map<std::string, CMap_coefficients_map_7>          CMap_coefficients_map_8;
      
      typedef std::map<std::string, unsigned>                         CMap_resolution_map_1;
      
      typedef std::map<std::string, CMap_resolution_map_1>            CMap_resolution_map_2;
      
      typedef std::map<std::string, CMap_resolution_map_2>            CMap_resolution_map_3;
      
      typedef std::map<std::string, CMap_resolution_map_3>            CMap_resolution_map_4;
      
      typedef std::map<std::string, CMap_resolution_map_4>            CMap_resolution_map_5;
      
      typedef std::map<std::string, CMap_resolution_map_5>            CMap_resolution_map_6;
      
      typedef std::map<std::string, CMap_resolution_map_6>            CMap_resolution_map_7;
      
      typedef std::map<std::string, CMap_resolution_map_7>            CMap_resolution_map_8;
      
      typedef SBL::CADS::T_Directed_acyclic_graph_with_layers<std::string> Wildcards_DAG;
      
      //! \name Attributes
      //! @{
      
    //private:
    public:

      //Input

      //! Input file name for this force field
      static std::string s_file_name;
      
      //Parameters

      //! Multiplicative factor for distance terms
      static bool s_is_nanometer;

      static bool s_is_kilojoule;
      
      //! Tag for the unit for angles. If degree, convert them in radian
      static bool s_is_degree;
      
      //! Tag for the unit for electric charge. If coulomb, convert them in q electron
      static bool s_is_coulomb;
	
      static bool s_ignore_1_3_interactions;
      
      //! Number of secondary structure element types
      static unsigned s_nb_sse_types;
      
      //! Molecule types : mapping between their name and their
      //! representation here for accessing the parameters.
      static Index_to_type_map s_index_to_type;
      
      static Name_to_index_map s_name_to_index;
      
      //! Secondary structure associated to the input molecule, if any
      //! : the integer corresponds to the secondary structure type
      //! index in corresponding arrays
      static std::vector<unsigned> s_secondary_structure;
      
      //! For bond length potential energy calculations
      static Binary_length_map s_equilibrium_bond_length;
      
      //! name rk_r/2 in Wales code
      static Binary_length_energy_constant_map s_bond_length_force_constant;
      
      //! For bond angle potential energy calculations
      static Ternary_angle_map s_equilibrium_bond_angle;
      
      //! name rk_theta/2 in Wales code
      static Ternary_angle_energy_map s_bond_angle_force_constant;
      
      //! For Urey Bradley potential energy calculations
      static Ternary_length_map s_equilibrium_Urey_Bradley;

      //! For Urey Bradley potential energy calculations
      static Ternary_length_energy_constant_map s_Urey_Bradley_force_constant;
      
      //! For torsion angle potential energy calculations
      static Quinternary_torsion_angle_map s_equilibrium_torsion_angle;
      
      //! For torsion angle potential energy calculations
      static Quinternary_torsion_energy_map s_torsion_angle_force_constant;
      
      //! For torsion angle potential energy calculations
      static Quinternary_torsion_angle_map s_equilibrium_improper_angle;
      
      //! For cmap correction calculations
      static CMap_coefficients_map_8 s_cmap_coefficients;
      
      //! For cmap correction calculations
      static CMap_resolution_map_8 s_cmap_resolutions;
      
      //! For torsion angle potential energy calculations
      static Quinternary_torsion_angle_energy_map s_improper_angle_force_constant;
      
      //! Defines the four coefficients for each secondary structure element.
      static Binary_coefficients_parameters_map s_dihedral_coefficients;
            
      //! For attractive vdW potential energy calculations
      static Binary_attractive_map s_Lennard_Jones_attractive_constants;
      
      //! For repulsive vdW potential energy calculations
      static Binary_repulsive_map s_Lennard_Jones_repulsive_constants;
      
      //! For epsilon vdW potential energy calculations
      static Unary_energy_nonbonded_map s_Lennard_Jones_epsilon_constants;
      
      //! For sigma vdW potential energy calculations
      static Unary_length_nonbonded_map s_Lennard_Jones_sigma_constants;
      
      //! fudge Lennard Jones constant
      static FT s_fudge_LJ_constant;
      static FT s_fudge_LJ14_constant;
      
      //! electrostatic charges (default is 0 for all)
      static Unary_charge_map s_electrostatic_charges;
      
      //! fudge screening factor constant
      static FT s_fudge_QQ_constant;
      static FT s_fudge_QQ14_constant;

      static Wildcards_DAG s_dag;

      static inline typename UnitSystemTraits::Length_quantity get_input_length_unit(void);

      static inline typename UnitSystemTraits::Molar_energy_quantity get_input_molar_energy_unit(void);

      static inline typename UnitSystemTraits::Angle_quantity get_input_angle_unit(void);

      static inline typename UnitSystemTraits::Charge_quantity get_input_charge_unit(void);
      
      static inline void set_equilibrium_bond_length(const std::string& p1, const std::string& p2, const FT& v);
      
      static inline void set_bond_length_force_constant(const std::string& p1, const std::string& p2, const FT& v);
      
      static inline void set_equilibrium_bond_angle(const std::string& p1, const std::string& p2, const std::string& p3, const FT& v);
      
      static inline void set_bond_angle_force_constant(const std::string& p1, const std::string& p2, const std::string& p3, const FT& v);
      
      static inline void set_equilibrium_Urey_Bradley(const std::string& p1, const std::string& p2, const std::string& p3, const FT& v);
      
      static inline void set_Urey_Bradley_force_constant(const std::string& p1, const std::string& p2, const std::string& p3, const FT& v);
            
      static inline void set_equilibrium_torsion_angle(const std::string& p1, const std::string& p2, const std::string& p3, const std::string& p4, unsigned n, const FT& v);
      
      static inline void set_torsion_angle_force_constant(const std::string& p1, const std::string& p2, const std::string& p3, const std::string& p4, unsigned n, const FT& v);
      
            
      static inline void set_equilibrium_improper_angle(const std::string& p1, const std::string& p2, const std::string& p3, const std::string& p4, unsigned n, const FT& v);
      
      static inline void set_improper_angle_force_constant(const std::string& p1, const std::string& p2, const std::string& p3, const std::string& p4, unsigned n, const FT& v);
      
      static inline void set_cmap_resolution(const std::string& p1, const std::string& p2, const std::string& p3, const std::string& p4, const std::string& p5, const std::string& p6, const std::string& p7, const std::string& p8, unsigned resolution);
      
      static inline void set_cmap_coefficients(const std::string& p1, const std::string& p2, const std::string& p3, const std::string& p4, const std::string& p5, const std::string& p6, const std::string& p7, const std::string& p8, const std::map<FT, std::map<FT, FT> >& coefficients);
      
      static inline void set_dihedral_coefficient(unsigned ss_rep, unsigned num_coeff, const FT& v);
      
      static inline void set_Lennard_Jones_attractive_constant(const std::string& p1, const std::string& p2, const FT& v);

      static inline void set_Lennard_Jones_repulsive_constant(const std::string& p1, const std::string& p2, const FT& v);

      static inline void set_Lennard_Jones_epsilon_constant(unsigned index, const FT& v);

      static inline void set_Lennard_Jones_sigma_constant(unsigned index, const FT& v);

      static inline void set_fudge_LJ_constant(const FT& v);
      
      static inline void set_fudge_LJ14_constant(const FT& v);

      static inline void set_electrostatic_charge(unsigned index, const FT& v);

      static inline void set_fudge_QQ_constant(const FT& v);
      
      static inline void set_fudge_QQ14_constant(const FT& v);

      //! @}
      //! \name Mandatory Requirements
      //! @{
      
    public:

      //! \copydoc SBL::IO::Loader_base::add_options
      inline boost::program_options::options_description add_options(void)const;

      //! \copydoc SBL::IO::Loader_base::load
      inline bool load(unsigned verbose = 0, std::ostream& out = std::cout);

      //! \copydoc SBL::IO::Loader_base::check_options
      inline bool check_options(std::string& message)const;

      //! \copydoc SBL::IO::Loader_base::get_output_prefix
      inline std::string get_output_prefix(void)const;

      //! \copydoc SBL::IO::Loader_base::get_name
      inline std::string get_name(void)const;

      
      static inline void set_file_name(const std::string& file_name);
      
      //! Set a multiplicative factor for changing the metric unit of the force field.
      static inline void set_is_nanometer(bool is_nanometer);
      
      //! Set a multiplicative factor for changing the force constant unit of the force field.
      static inline void set_is_kilojoule(bool is_kilojoule);

      //! If true, angles are assumed to be expressed in degree rather than radian.
      static inline void set_is_degree(bool is_degree);

      //! If true, electric charge are assumed to be expressed in coulombs rather than q-electron.
      static inline void set_is_coulomb(bool is_coulomb);

      //! When using a non-bonded visitor with a threshold, one can ignore 1_3 interactions here.
      static inline void set_ignore_1_3_interactions(bool ignore_angles);

      static inline bool ignore_1_3_interactions(void);
      
      //! @}
      //! \name XML Parser
      //! @{
      
    private:  

      static inline bool has_key(rapidxml::xml_node<>* node, const std::string& key);

      static inline std::string get_value(rapidxml::xml_node<>* node, const std::string& key);

      static inline std::string get_value(rapidxml::xml_node<>* node, const std::string& key, std::string);

      static inline int get_value(rapidxml::xml_node<>* node, const std::string& key, int);

      static inline FT get_value(rapidxml::xml_node<>* node, const std::string& key, FT);

      static inline FT get_rational_value(rapidxml::xml_node<>* node, const std::string& key, FT);

      template <class Unit, class UnaryMap>
      static inline
      Unit
      find_parameter(const Covalent_structure& C, const Particle_rep& p, UnaryMap& map);
      
      template <class Unit, class BinaryMap>
      static inline
      Unit
      find_parameter(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, BinaryMap& map);
      
      template <class Unit, class TernaryMap>
      static inline
      Unit
      find_parameter(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, TernaryMap& map);
      
      template <class QuinternaryMap>
      static inline
      const typename QuinternaryMap::mapped_type::mapped_type::mapped_type::mapped_type*
      find_parameter(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t, QuinternaryMap& map);
      
    private:

      static inline void parse_force_field(unsigned verbose, std::ostream& out);
      
      static inline void parse_force_field_parameter_type(rapidxml::xml_node<>* a_node, unsigned verbose, std::ostream& out);
      
      static inline void parse_force_field_atom_types(rapidxml::xml_node<>* a_node);
      
      static inline void parse_force_field_residues(rapidxml::xml_node<>* a_node);
      
      static inline void parse_force_field_residue(const std::string& res_name, rapidxml::xml_node<>* a_node);
      
      static inline void parse_force_field_ss_types(rapidxml::xml_node<>* a_node);
      
      static inline void parse_force_field_ss(rapidxml::xml_node<>* a_node);
      
      static inline void parse_force_field_harmonic_bond_force(rapidxml::xml_node<>* a_node);
      
      static inline void parse_force_field_Urey_Bradley_force(rapidxml::xml_node<>* a_node);
      
      static inline void parse_force_field_harmonic_angle_force(rapidxml::xml_node<>* a_node);
      
      static inline void parse_force_field_periodic_torsion_force(rapidxml::xml_node<>* a_node);
      
      static inline void parse_force_field_cmap_force(rapidxml::xml_node<>* a_node);
      
      static inline void parse_force_field_non_bonded_force(rapidxml::xml_node<>* a_node);
      
      //! @}
      //! \name Accessors
      //! @{
      
    public:
            
      //For bond length potential energy calculations
      static inline typename UnitSystemTraits::Length_quantity get_equilibrium_bond_length(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q);
      static inline typename UnitSystemTraits::Length_quantity get_equilibrium_bond_length(const Covalent_structure& C, const typename Covalent_structure::Bond_rep& b){
        Particle_rep p = C.get_particle_rep(b,0);
        Particle_rep q = C.get_particle_rep(b,1);
        return get_equilibrium_bond_length(C,p,q);
      }

      //name rk_r in Wales code
      static inline typename UnitSystemTraits::Bond_force_constant_quantity get_bond_length_force_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q);
      static inline typename UnitSystemTraits::Bond_force_constant_quantity get_bond_length_force_constant(const Covalent_structure& C, const typename Covalent_structure::Bond_rep& b){
          Particle_rep p = C.get_particle_rep(b,0);
          Particle_rep q = C.get_particle_rep(b,1);
          return get_bond_length_force_constant(C,p,q);
      }

      //For bond angle potential energy calculations
      static inline typename UnitSystemTraits::Angle_quantity get_equilibrium_bond_angle(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r);
      static inline typename UnitSystemTraits::Angle_quantity get_equilibrium_bond_angle(const Covalent_structure& C, const typename Covalent_structure::Bond_angle_rep& b){
          Particle_rep p = C.get_particle_rep(b,0);
          Particle_rep q = C.get_particle_rep(b,1);
          Particle_rep r = C.get_particle_rep(b,2);
          return get_equilibrium_bond_angle(C,p,q,r);
      }
      
      //name rk_theta in Wales code
      static inline typename UnitSystemTraits::Angle_force_constant_quantity  get_bond_angle_force_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r);
      static inline typename UnitSystemTraits::Angle_force_constant_quantity  get_bond_angle_force_constant(const Covalent_structure& C, const typename Covalent_structure::Bond_angle_rep& b){
          Particle_rep p = C.get_particle_rep(b,0);
          Particle_rep q = C.get_particle_rep(b,1);
          Particle_rep r = C.get_particle_rep(b,2);
          return get_bond_angle_force_constant(C,p,q,r);
      }

      //For bond angle potential energy calculations
      static inline typename UnitSystemTraits::Length_quantity get_equilibrium_Urey_Bradley(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r);
      static inline typename UnitSystemTraits::Length_quantity get_equilibrium_Urey_Bradley(const Covalent_structure& C, const typename Covalent_structure::Bond_angle_rep& b){
          Particle_rep p = C.get_particle_rep(b,0);
          Particle_rep q = C.get_particle_rep(b,1);
          Particle_rep r = C.get_particle_rep(b,2);
          return get_equilibrium_Urey_Bradley(C,p,q,r);
      }

      //
      static inline typename UnitSystemTraits::Bond_force_constant_quantity get_Urey_Bradley_force_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r);
      static inline typename UnitSystemTraits::Bond_force_constant_quantity get_Urey_Bradley_force_constant(const Covalent_structure& C, const typename Covalent_structure::Bond_angle_rep& b){
          Particle_rep p = C.get_particle_rep(b,0);
          Particle_rep q = C.get_particle_rep(b,1);
          Particle_rep r = C.get_particle_rep(b,2);
          return get_Urey_Bradley_force_constant(C,p,q,r);
      }
      
      //For torsion angle potential energy calculations
      static inline const std::map<unsigned, typename UnitSystemTraits::Angle_quantity>* get_equilibrium_torsion_angles(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t);
      static inline const std::map<unsigned, typename UnitSystemTraits::Angle_quantity>* get_equilibrium_torsion_angles(const Covalent_structure& C, const typename Covalent_structure::Torsion_angle_rep& b){
          Particle_rep p = C.get_particle_rep(b,0);
          Particle_rep q = C.get_particle_rep(b,1);
          Particle_rep r = C.get_particle_rep(b,2);
          Particle_rep t = C.get_particle_rep(b,3);
          return get_equilibrium_torsion_angles(C,p,q,r,t);
      }
      
      static inline const std::map<unsigned, typename UnitSystemTraits::Molar_energy_quantity>* get_torsion_angle_force_constants(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t);
      static inline const std::map<unsigned, typename UnitSystemTraits::Molar_energy_quantity>* get_torsion_angle_force_constants(const Covalent_structure& C, const typename Covalent_structure::Torsion_angle_rep& b){
          Particle_rep p = C.get_particle_rep(b,0);
          Particle_rep q = C.get_particle_rep(b,1);
          Particle_rep r = C.get_particle_rep(b,2);
          Particle_rep t = C.get_particle_rep(b,3);
          return get_torsion_angle_force_constants(C,p,q,r,t);
      }

      static inline unsigned get_torsion_angle_number_of_periods(const Covalent_structure& C, const typename Covalent_structure::Torsion_angle_rep& b){
	if(get_equilibrium_torsion_angles(C,b) == NULL)
	  return 0;
	else
          return get_equilibrium_torsion_angles(C,b)->size();
      }

      static inline std::tuple<unsigned,typename UnitSystemTraits::Angle_quantity,typename UnitSystemTraits::Molar_energy_quantity> get_torsion_angle_parameters(const Covalent_structure& C, const typename Covalent_structure::Torsion_angle_rep& b,unsigned i){

          // auto map1 = get_equilibrium_torsion_angles(C,b);
          // auto map2 = get_torsion_angle_force_constants(C,b);
          //auto it1 = get_equilibrium_torsion_angles(C,b)->begin();
          auto it2 = get_torsion_angle_force_constants(C,b)->begin();
          int j = 0;
          for(auto it1 = get_equilibrium_torsion_angles(C,b)->begin(); it1!= get_equilibrium_torsion_angles(C,b)->end(); it1++,it2++,j++){
              if(j == i){
                  return std::tuple<unsigned,typename UnitSystemTraits::Angle_quantity,typename UnitSystemTraits::Molar_energy_quantity>{it1->first,it1->second,it2->second};
              }
          }
	  
	  assert(false);
	  return std::tuple<unsigned,typename UnitSystemTraits::Angle_quantity,typename UnitSystemTraits::Molar_energy_quantity>();
      }

      static inline std::tuple<unsigned,typename UnitSystemTraits::Angle_quantity,typename UnitSystemTraits::Angle_force_constant_quantity> get_improper_angle_parameters(const Covalent_structure& C, const typename Covalent_structure::Torsion_angle_rep& b){

          auto a = get_equilibrium_improper_angle(C,b);
          auto k = get_improper_angle_force_constant(C,b);
	  return std::tuple<unsigned,typename UnitSystemTraits::Angle_quantity,typename UnitSystemTraits::Angle_force_constant_quantity>{1, a, k};
      }

      
      //For improper angle potential energy calculations
      static inline typename UnitSystemTraits::Angle_quantity get_equilibrium_improper_angle(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t);
      static inline typename UnitSystemTraits::Angle_quantity get_equilibrium_improper_angle(const Covalent_structure& C, const typename Covalent_structure::Torsion_angle_rep& b){
          Particle_rep p = C.get_particle_rep(b,0);
          Particle_rep q = C.get_particle_rep(b,1);
          Particle_rep r = C.get_particle_rep(b,2);
          Particle_rep t = C.get_particle_rep(b,3);
          return get_equilibrium_improper_angle(C,p,q,r,t);
      }
      
      static inline typename UnitSystemTraits::Angle_force_constant_quantity get_improper_angle_force_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t);
      static inline typename UnitSystemTraits::Angle_force_constant_quantity get_improper_angle_force_constant(const Covalent_structure& C, const typename Covalent_structure::Torsion_angle_rep& b){
          Particle_rep p = C.get_particle_rep(b,0);
          Particle_rep q = C.get_particle_rep(b,1);
          Particle_rep r = C.get_particle_rep(b,2);
          Particle_rep t = C.get_particle_rep(b,3);
          return get_improper_angle_force_constant(C,p,q,r,t);
      }
      
      static inline unsigned get_cmap_resolution(const Covalent_structure& C, const Particle_rep& p1, const Particle_rep& p2, const Particle_rep& p3, const Particle_rep& p4, const Particle_rep& q1, const Particle_rep& q2, const Particle_rep& q3, const Particle_rep& q4);
      
      static inline const CMap_coefficients_map* get_cmap_coefficients(const Covalent_structure& C, const Particle_rep& p1, const Particle_rep& p2, const Particle_rep& p3, const Particle_rep& p4, const Particle_rep& q1, const Particle_rep& q2, const Particle_rep& q3, const Particle_rep& q4);
      
      
      //Defines the four coefficients for each secondary structure
      //element.
      static inline typename UnitSystemTraits::Molar_energy_quantity get_dihedral_coefficient(const Covalent_structure& C, const Particle_rep& p, unsigned i);
      
      //For vdW potential energy calculations
      static inline typename UnitSystemTraits::LJ_6_quantity  get_Lennard_Jones_attractive_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q);
      
      static inline typename UnitSystemTraits::LJ_12_quantity  get_Lennard_Jones_repulsive_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q);  
      
      static inline typename UnitSystemTraits::Molar_energy_quantity get_Lennard_Jones_epsilon_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q);  
      
      static inline typename UnitSystemTraits::Charge_quantity  get_electrostatic_charge(const Covalent_structure& C, const Particle_rep& p);   
       
      static inline typename UnitSystemTraits::Dielectric_constant_quantity get_dielectric_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q);      
      
      //! @}
      
    };//end struct T_Potential_energy_parameters

    //Implementation
      
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    std::string
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_file_name = "";
      
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    bool
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_is_nanometer = false;
      
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    bool
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_is_kilojoule = false;
    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    bool
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_is_degree = false; 
    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    bool
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_is_coulomb = false; 
    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    bool
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_ignore_1_3_interactions = false; 
    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    unsigned
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_nb_sse_types = 0;
        
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::Index_to_type_map 
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_index_to_type;
        
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::Name_to_index_map 
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_name_to_index;
        
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    std::vector<unsigned>
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_secondary_structure;
                  
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::Binary_length_map
      T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_equilibrium_bond_length;
    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::Binary_length_energy_constant_map
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_bond_length_force_constant;
      
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::Ternary_angle_map
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_equilibrium_bond_angle;

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::Ternary_angle_energy_map
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_bond_angle_force_constant;
      
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::Ternary_length_map
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_equilibrium_Urey_Bradley;

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::Ternary_length_energy_constant_map
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_Urey_Bradley_force_constant;
    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::Quinternary_torsion_angle_map
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_equilibrium_torsion_angle;

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::Quinternary_torsion_energy_map
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_torsion_angle_force_constant;
    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::Quinternary_torsion_angle_map
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_equilibrium_improper_angle;

    template <class CovalentStructure, class UnitSystemTraits, class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits, GetParticleName, FT>::CMap_coefficients_map_8
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits, GetParticleName, FT>::s_cmap_coefficients;

    template <class CovalentStructure, class UnitSystemTraits, class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits, GetParticleName, FT>::CMap_resolution_map_8
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits, GetParticleName, FT>::s_cmap_resolutions;
    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::Quinternary_torsion_angle_energy_map
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_improper_angle_force_constant;
            
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::Binary_coefficients_parameters_map
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_dihedral_coefficients;

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::Binary_attractive_map
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_Lennard_Jones_attractive_constants;
    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::Binary_repulsive_map
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_Lennard_Jones_repulsive_constants;
    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::Unary_energy_nonbonded_map
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_Lennard_Jones_epsilon_constants;
    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::Unary_length_nonbonded_map
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_Lennard_Jones_sigma_constants;
    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    FT
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_fudge_LJ_constant = 1;
    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    FT
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_fudge_LJ14_constant = 1;
      
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::Unary_charge_map
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_electrostatic_charges;
    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    FT
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_fudge_QQ_constant = 1;
    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    FT
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_fudge_QQ14_constant = 1;
        
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::Wildcards_DAG
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::s_dag;
    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    boost::program_options::options_description
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::add_options(void)const
    {

      boost::program_options::options_description options("Force Fields Parameters loader");
      options.add_options()
	("ff-parameters-filename",
	 boost::program_options::value<std::string>(&Self::s_file_name), 
	 "Force Fields parameters file name.")
	("ff-length-in-nanometer",
	 boost::program_options::value<bool>(&Self::s_is_nanometer)->default_value(false)->implicit_value(true), 
	 "Metric parameters specified in nanometer.")
	("ff-energy-in-kilojoule",
	 boost::program_options::value<bool>(&Self::s_is_kilojoule)->default_value(false)->implicit_value(true), 
	 "Energy parameters specified in kilojoule.")
	("ff-angle-in-degree",
	 boost::program_options::value<bool>(&Self::s_is_degree)->default_value(false)->implicit_value(true),
	 "Angle parameters specified in degree.") 
	("ff-charge-in-coulomb",
	 boost::program_options::value<bool>(&Self::s_is_coulomb)->default_value(false)->implicit_value(true), 
	 "Electric charge parameters specified in coulomb.")
	("ff-nonbonded-ignore_angles",
	 boost::program_options::value<bool>(&Self::s_ignore_1_3_interactions)->default_value(false)->implicit_value(true), 
	 "Ignore 1-3 interactions when visiting pairs of particles.");
	 
      return options;
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename UnitSystemTraits::Length_quantity 
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::get_input_length_unit(void)
    {
      if(Self::s_is_nanometer)
	return 1.*UnitSystemTraits::nanometers;
      else
	return 1.*UnitSystemTraits::angstroms;
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
     typename UnitSystemTraits::Molar_energy_quantity
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::get_input_molar_energy_unit(void)
    {
      if(Self::s_is_kilojoule)
	return 1.*UnitSystemTraits::kilojoules/UnitSystemTraits::moles;
      else
	return 1.*UnitSystemTraits::kilocalories/UnitSystemTraits::moles;
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename UnitSystemTraits::Angle_quantity 
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::get_input_angle_unit(void)
    {
      if(Self::s_is_degree)
	return 1.*UnitSystemTraits::degrees;
      else
	return 1.*UnitSystemTraits::radians;
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename UnitSystemTraits::Charge_quantity 
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::get_input_charge_unit(void)
    {
      if(Self::s_is_coulomb)
	return 1.*UnitSystemTraits::coulombs;
      else
	return 1.*UnitSystemTraits::q_electron;
    }
    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::set_equilibrium_bond_length(const std::string& p1, const std::string& p2, const FT& v)
    {
      //Ordering names so that we have a unique search to make.      
      typename Binary_length_map::iterator find1 = Self::s_equilibrium_bond_length.find(p1);

      if(find1 == Self::s_equilibrium_bond_length.end())
	find1 = Self::s_equilibrium_bond_length.insert(std::make_pair(p1, Unary_length_map())).first;

      find1->second[p2] = v*Self::get_input_length_unit();
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::set_bond_length_force_constant(const std::string& p1, const std::string& p2, const FT& v)
    {      
      typename Binary_length_energy_constant_map::iterator find1 = Self::s_bond_length_force_constant.find(p1);

      if(find1 == Self::s_bond_length_force_constant.end())
	find1 = Self::s_bond_length_force_constant.insert(std::make_pair(p1, Unary_length_energy_constant_map())).first;

      find1->second[p2] = v*Self::get_input_molar_energy_unit()/Self::get_input_length_unit()/Self::get_input_length_unit();
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::set_equilibrium_bond_angle(const std::string& p1, const std::string& p2, const std::string& p3, const FT& v)
    {
      typename Ternary_angle_map::iterator find1 = Self::s_equilibrium_bond_angle.find(p1);

      if(find1 == Self::s_equilibrium_bond_angle.end())
	find1 = Self::s_equilibrium_bond_angle.insert(std::make_pair(p1, Binary_angle_map())).first;

      typename Binary_angle_map::iterator find2 = find1->second.find(p2);

      if(find2 == find1->second.end())
	find2 = find1->second.insert(std::make_pair(p2, Unary_angle_map())).first;

      find2->second[p3] = v*Self::get_input_angle_unit();
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::set_bond_angle_force_constant(const std::string& p1, const std::string& p2, const std::string& p3, const FT& v)
    {
      typename Ternary_angle_energy_map::iterator find1 = Self::s_bond_angle_force_constant.find(p1);

      if(find1 == Self::s_bond_angle_force_constant.end())
	find1 = Self::s_bond_angle_force_constant.insert(std::make_pair(p1, Binary_angle_energy_map())).first;

      typename Binary_angle_energy_map::iterator find2 = find1->second.find(p2);

      if(find2 == find1->second.end())
	find2 = find1->second.insert(std::make_pair(p2, Unary_angle_energy_map())).first;

      // find2->second[p3] = v*Self::get_input_molar_energy_unit()/Self::get_input_angle_unit()/Self::get_input_angle_unit();
      find2->second[p3] = v*Self::get_input_molar_energy_unit()/UnitSystemTraits::radians/UnitSystemTraits::radians;
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::set_equilibrium_Urey_Bradley(const std::string& p1, const std::string& p2, const std::string& p3, const FT& v)
    {
      typename Ternary_length_map::iterator find1 = Self::s_equilibrium_Urey_Bradley.find(p1);

      if(find1 == Self::s_equilibrium_Urey_Bradley.end())
	find1 = Self::s_equilibrium_Urey_Bradley.insert(std::make_pair(p1, Binary_length_map())).first;

      typename Binary_length_map::iterator find2 = find1->second.find(p2);

      if(find2 == find1->second.end())
	find2 = find1->second.insert(std::make_pair(p2, Unary_length_map())).first;

      find2->second[p3] = v*Self::get_input_length_unit();
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::set_Urey_Bradley_force_constant(const std::string& p1, const std::string& p2, const std::string& p3, const FT& v)
    {
      typename Ternary_length_energy_constant_map::iterator find1 = Self::s_Urey_Bradley_force_constant.find(p1);

      if(find1 == Self::s_Urey_Bradley_force_constant.end())
	find1 = Self::s_Urey_Bradley_force_constant.insert(std::make_pair(p1, Binary_length_energy_constant_map())).first;

      typename Binary_length_energy_constant_map::iterator find2 = find1->second.find(p2);

      if(find2 == find1->second.end())
	find2 = find1->second.insert(std::make_pair(p2, Unary_length_energy_constant_map())).first;

      find2->second[p3] = v*Self::get_input_molar_energy_unit()/Self::get_input_length_unit()/Self::get_input_length_unit();
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::set_equilibrium_torsion_angle(const std::string& p1, const std::string& p2, const std::string& p3, const std::string& p4, unsigned n, const FT& v)
    {      
      typename Quinternary_torsion_angle_map::iterator find1 = Self::s_equilibrium_torsion_angle.find(p1);

      if(find1 == Self::s_equilibrium_torsion_angle.end())
	find1 = Self::s_equilibrium_torsion_angle.insert(std::make_pair(p1, Quaternary_torsion_angle_map())).first;

      typename Quaternary_torsion_angle_map::iterator find2 = find1->second.find(p2);

      if(find2 == find1->second.end())
	find2 = find1->second.insert(std::make_pair(p2, Ternary_torsion_angle_map())).first;

      typename Ternary_torsion_angle_map::iterator find3 = find2->second.find(p3);

      if(find3 == find2->second.end())
	find3 = find2->second.insert(std::make_pair(p3, Binary_torsion_angle_map())).first;

      typename Binary_torsion_angle_map::iterator find4 = find3->second.find(p4);

      if(find4 == find3->second.end())
	find4 = find3->second.insert(std::make_pair(p4, Unary_torsion_angle_map())).first;

      find4->second[n] = v*Self::get_input_angle_unit();
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::set_torsion_angle_force_constant(const std::string& p1, const std::string& p2, const std::string& p3, const std::string& p4, unsigned n, const FT& v)
    {
      typename Quinternary_torsion_energy_map::iterator find1 = Self::s_torsion_angle_force_constant.find(p1);

      if(find1 == Self::s_torsion_angle_force_constant.end())
	find1 = Self::s_torsion_angle_force_constant.insert(std::make_pair(p1, Quaternary_torsion_energy_map())).first;

      typename Quaternary_torsion_energy_map::iterator find2 = find1->second.find(p2);

      if(find2 == find1->second.end())
	find2 = find1->second.insert(std::make_pair(p2, Ternary_torsion_energy_map())).first;

      typename Ternary_torsion_energy_map::iterator find3 = find2->second.find(p3);

      if(find3 == find2->second.end())
	find3 = find2->second.insert(std::make_pair(p3, Binary_torsion_energy_map())).first;

      typename Binary_torsion_energy_map::iterator find4 = find3->second.find(p4);

      if(find4 == find3->second.end())
	find4 = find3->second.insert(std::make_pair(p4, Unary_torsion_energy_map())).first;

      find4->second[n] = v*Self::get_input_molar_energy_unit();
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::set_equilibrium_improper_angle(const std::string& p1, const std::string& p2, const std::string& p3, const std::string& p4, unsigned n, const FT& v)
    {      
      typename Quinternary_torsion_angle_map::iterator find1 = Self::s_equilibrium_improper_angle.find(p1);

      if(find1 == Self::s_equilibrium_improper_angle.end())
	find1 = Self::s_equilibrium_improper_angle.insert(std::make_pair(p1, Quaternary_torsion_angle_map())).first;

      typename Quaternary_torsion_angle_map::iterator find2 = find1->second.find(p2);

      if(find2 == find1->second.end())
	find2 = find1->second.insert(std::make_pair(p2, Ternary_torsion_angle_map())).first;

      typename Ternary_torsion_angle_map::iterator find3 = find2->second.find(p3);

      if(find3 == find2->second.end())
	find3 = find2->second.insert(std::make_pair(p3, Binary_torsion_angle_map())).first;

      typename Binary_torsion_angle_map::iterator find4 = find3->second.find(p4);

      if(find4 == find3->second.end())
	find4 = find3->second.insert(std::make_pair(p4, Unary_torsion_angle_map())).first;

      find4->second[n] = v*Self::get_input_angle_unit();
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::set_improper_angle_force_constant(const std::string& p1, const std::string& p2, const std::string& p3, const std::string& p4, unsigned n, const FT& v)
    {
      typename Quinternary_torsion_angle_energy_map::iterator find1 = Self::s_improper_angle_force_constant.find(p1);

      if(find1 == Self::s_improper_angle_force_constant.end())
	find1 = Self::s_improper_angle_force_constant.insert(std::make_pair(p1, Quaternary_torsion_angle_energy_map())).first;

      typename Quaternary_torsion_angle_energy_map::iterator find2 = find1->second.find(p2);

      if(find2 == find1->second.end())
	find2 = find1->second.insert(std::make_pair(p2, Ternary_torsion_angle_energy_map())).first;

      typename Ternary_torsion_angle_energy_map::iterator find3 = find2->second.find(p3);

      if(find3 == find2->second.end())
	find3 = find2->second.insert(std::make_pair(p3, Binary_torsion_angle_energy_map())).first;

      typename Binary_torsion_angle_energy_map::iterator find4 = find3->second.find(p4);

      if(find4 == find3->second.end())
	find4 = find3->second.insert(std::make_pair(p4, Unary_torsion_angle_energy_map())).first;

      // find4->second[n] = v*Self::get_input_molar_energy_unit()/Self::get_input_angle_unit()/Self::get_input_angle_unit();
      find4->second[n] = v*Self::get_input_molar_energy_unit()/UnitSystemTraits::radians/UnitSystemTraits::radians;
    }

    template <class CovalentStructure, class UnitSystemTraits, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits, GetParticleName, FT>::set_cmap_resolution(const std::string& p1, const std::string& p2, const std::string& p3, const std::string& p4, const std::string& p5, const std::string& p6, const std::string& p7, const std::string& p8, unsigned resolution)
    {
      typename CMap_resolution_map_8::iterator find1 = Self::s_cmap_resolutions.find(p1);

      if(find1 == Self::s_cmap_resolutions.end())
	find1 = Self::s_cmap_resolutions.insert(std::make_pair(p1, CMap_resolution_map_7())).first;
      
      typename CMap_resolution_map_7::iterator find2 = find1->second.find(p2);

      if(find2 == find1->second.end())
	find2 = find1->second.insert(std::make_pair(p2, CMap_resolution_map_6())).first;
      
      typename CMap_resolution_map_6::iterator find3 = find2->second.find(p3);

      if(find3 == find2->second.end())
	find3 = find2->second.insert(std::make_pair(p3, CMap_resolution_map_5())).first;
      
      typename CMap_resolution_map_5::iterator find4 = find3->second.find(p4);

      if(find4 == find3->second.end())
	find4 = find3->second.insert(std::make_pair(p4, CMap_resolution_map_4())).first;
      
      typename CMap_resolution_map_4::iterator find5 = find4->second.find(p5);

      if(find5 == find4->second.end())
	find5 = find4->second.insert(std::make_pair(p5, CMap_resolution_map_3())).first;
      
      typename CMap_resolution_map_3::iterator find6 = find5->second.find(p6);

      if(find6 == find5->second.end())
	find6 = find5->second.insert(std::make_pair(p6, CMap_resolution_map_2())).first;
      
      typename CMap_resolution_map_2::iterator find7 = find6->second.find(p7);

      if(find7 == find6->second.end())
	find7 = find6->second.insert(std::make_pair(p7, CMap_resolution_map_1())).first;

      find7->second[p8] = resolution;
    }

    template <class CovalentStructure, class UnitSystemTraits, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits, GetParticleName, FT>::set_cmap_coefficients(const std::string& p1, const std::string& p2, const std::string& p3, const std::string& p4, const std::string& p5, const std::string& p6, const std::string& p7, const std::string& p8, const std::map<FT, std::map<FT, FT> >& coefficients)
    {
      typename CMap_coefficients_map_8::iterator find1 = Self::s_cmap_coefficients.find(p1);

      if(find1 == Self::s_cmap_coefficients.end())
	find1 = Self::s_cmap_coefficients.insert(std::make_pair(p1, CMap_coefficients_map_7())).first;
      
      typename CMap_coefficients_map_7::iterator find2 = find1->second.find(p2);

      if(find2 == find1->second.end())
	find2 = find1->second.insert(std::make_pair(p2, CMap_coefficients_map_6())).first;
      
      typename CMap_coefficients_map_6::iterator find3 = find2->second.find(p3);

      if(find3 == find2->second.end())
	find3 = find2->second.insert(std::make_pair(p3, CMap_coefficients_map_5())).first;
      
      typename CMap_coefficients_map_5::iterator find4 = find3->second.find(p4);

      if(find4 == find3->second.end())
	find4 = find3->second.insert(std::make_pair(p4, CMap_coefficients_map_4())).first;
      
      typename CMap_coefficients_map_4::iterator find5 = find4->second.find(p5);

      if(find5 == find4->second.end())
	find5 = find4->second.insert(std::make_pair(p5, CMap_coefficients_map_3())).first;
      
      typename CMap_coefficients_map_3::iterator find6 = find5->second.find(p6);

      if(find6 == find5->second.end())
	find6 = find5->second.insert(std::make_pair(p6, CMap_coefficients_map_2())).first;
      
      typename CMap_coefficients_map_2::iterator find7 = find6->second.find(p7);

      if(find7 == find6->second.end())
	find7 = find6->second.insert(std::make_pair(p7, CMap_coefficients_map_1())).first;

      find7->second[p8] = coefficients;
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::set_dihedral_coefficient(unsigned ss_rep, unsigned num_coeff, const FT& v)
    {
      while(ss_rep >= Self::s_dihedral_coefficients.size())
	Self::s_dihedral_coefficients.push_back(std::vector<typename UnitSystemTraits::Molar_energy_quantity>(4, 0));
      Self::s_dihedral_coefficients[ss_rep][num_coeff] = v*Self::get_input_molar_energy_unit();
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::set_Lennard_Jones_attractive_constant(const std::string& p1, const std::string& p2, const FT& v)
    {
      typename Binary_attractive_map::iterator find1 = Self::s_Lennard_Jones_attractive_constants.find(p1);

      if(find1 == Self::s_Lennard_Jones_attractive_constants.end())
	find1 = Self::s_Lennard_Jones_attractive_constants.insert(std::make_pair(p1, Unary_attractive_map())).first;
      auto u2 = Self::get_input_length_unit()*Self::get_input_length_unit();
      find1->second[p2] = v*u2*u2*u2;
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::set_Lennard_Jones_repulsive_constant(const std::string& p1, const std::string& p2, const FT& v)
    {
      typename Binary_repulsive_map::iterator find1 = Self::s_Lennard_Jones_repulsive_constants.find(p1);

      if(find1 == Self::s_Lennard_Jones_repulsive_constants.end())
	find1 = Self::s_Lennard_Jones_repulsive_constants.insert(std::make_pair(p1, Unary_repulsive_map())).first;

      auto u2 = Self::get_input_length_unit()*Self::get_input_length_unit();
      auto u6 = u2*u2*u2;
      find1->second[p2] = v*u6*u6;
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::set_Lennard_Jones_epsilon_constant(unsigned index, const FT& v)
    {
      Self::s_Lennard_Jones_epsilon_constants[index] = v*Self::get_input_molar_energy_unit();
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::set_Lennard_Jones_sigma_constant(unsigned index, const FT& v)
    {
      Self::s_Lennard_Jones_sigma_constants[index] = v*Self::get_input_length_unit();
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::set_fudge_LJ_constant(const FT& v)
    {
      Self::s_fudge_LJ_constant = v;
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::set_fudge_LJ14_constant(const FT& v)
    {
      Self::s_fudge_LJ14_constant = v;
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::set_electrostatic_charge(unsigned index, const FT& v)
    {
      Self::s_electrostatic_charges[index] = v*Self::get_input_charge_unit();
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::set_fudge_QQ_constant(const FT& v)
    {
      Self::s_fudge_QQ_constant = v;
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::set_fudge_QQ14_constant(const FT& v)
    {
      Self::s_fudge_QQ14_constant = v;
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::parse_force_field(unsigned verbose, std::ostream& out)
    {
      //Prepare the DAG of names with the root wild card
      Self::s_dag.increment_maximal_height(3);
      Self::s_dag.add_vertex("*", 2);
      
     rapidxml::file<> xmlFile(Self::s_file_name.c_str());
     rapidxml::xml_document<> doc;
     doc.parse<0>(xmlFile.data());


      /*Get the root element node */
     rapidxml::xml_node<> *root_element = doc.first_node();

     if(root_element->type() == rapidxml::node_element)
	{
	  std::string name((const char*)root_element->name());
	  if(name.compare("ForceField") == 0)
	    Self::parse_force_field_parameter_type(root_element->first_node(), verbose, out);
	}
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::parse_force_field_parameter_type(rapidxml::xml_node<>* a_node, unsigned verbose, std::ostream& out)
    {
      rapidxml::xml_node<>* cur_node = NULL;

      for (cur_node = a_node; cur_node; cur_node = cur_node->next_sibling())
	{
	  if (cur_node->type() == rapidxml::node_element)
	    {
	      std::string name((const char*)cur_node->name());
	      if(verbose > 0)
		out << "-- Loading " << name << std::endl;
	      if(name.compare("AtomTypes") == 0)
		Self::parse_force_field_atom_types(cur_node);
	      if(name.compare("SecondaryStructureTypes") == 0)
		Self::parse_force_field_ss_types(cur_node);
	      if(name.compare("SecondaryStructure") == 0)
		Self::parse_force_field_ss(cur_node);
	      else if(name.compare("Residues") == 0)
		Self::parse_force_field_residues(cur_node);
	      else if(name.compare("HarmonicBondForce") == 0)
		Self::parse_force_field_harmonic_bond_force(cur_node);
	      else if(name.compare("UreyBradleyForce") == 0)
	      Self::parse_force_field_Urey_Bradley_force(cur_node);
	      else if(name.compare("HarmonicAngleForce") == 0)
		Self::parse_force_field_harmonic_angle_force(cur_node);
	      else if(name.compare("PeriodicTorsionForce") == 0)
		Self::parse_force_field_periodic_torsion_force(cur_node);
	      else if(name.compare("CMapForce") == 0)
		Self::parse_force_field_cmap_force(cur_node);
	      else if(name.compare("NonbondedForce") == 0)
		Self::parse_force_field_non_bonded_force(cur_node);
	    }

	}
      
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    bool
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    has_key(rapidxml::xml_node<>* node, const std::string& key)
    {
      return node->first_attribute(key.c_str()) != NULL;
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    std::string
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    get_value(rapidxml::xml_node<>* node, const std::string& key)
    {
      const char* val = node->first_attribute(key.c_str())->value();
      return std::string(val);
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    std::string
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    get_value(rapidxml::xml_node<>* node, const std::string& key, std::string)
    {
      return Self::get_value(node, key);
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    int
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    get_value(rapidxml::xml_node<>* node, const std::string& key, int)
    {
      return atoi(Self::get_value(node, key).c_str());
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    FT
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    get_value(rapidxml::xml_node<>* node, const std::string& key, FT)
    {
      return atof(Self::get_value(node, key).c_str());
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    FT
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    get_rational_value(rapidxml::xml_node<>* node, const std::string& key, FT)
    {
      std::istringstream iss(Self::get_value(node, key));
      CGAL::Gmpq q;
      iss >> q;
      return CGAL::to_double(q);
    }
    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::parse_force_field_atom_types(rapidxml::xml_node<>* a_node)
    {
      typename Wildcards_DAG::Vertex wildcard = *Self::s_dag.layer_begin(2);

      rapidxml::xml_node<> *cur_node = NULL;
      for (cur_node = a_node->first_node(); cur_node; cur_node = cur_node->next_sibling())
	{
	  if (cur_node->type() == rapidxml::node_element)
	    {
	      std::string node_name((const char*)cur_node->name());
	      if(node_name.compare("Type") == 0)
		{
		  int index = Self::get_value(cur_node, "name", int());
		  std::string name = Self::get_value(cur_node, "class", std::string());
		  std::string element = Self::get_value(cur_node, "element", std::string());
		  //FT mass = Self::get_rational_value(cur_node, "mass", FT());

		  Self::s_index_to_type.insert(std::make_pair(index, name));

		  std::list<typename Wildcards_DAG::Vertex> vertices;
		  Self::s_dag.find_vertices_compared_to_data(element + "*", std::back_inserter(vertices), Str_equal());
		  typename Wildcards_DAG::Vertex ev;
		  if(vertices.size() == 0)
		    {
		      ev = Self::s_dag.add_vertex(element + "*", 1);
		      Self::s_dag.add_edge(wildcard, ev);
		    }
		  else
		    ev = vertices.front();
		  vertices.clear();

		  if(name.find_first_of("*") == std::string::npos)
		    {
		      Self::s_dag.find_vertices_compared_to_data(name + "-*", std::back_inserter(vertices),  Str_equal());
		      if(vertices.size() == 0)
			{
			  typename Wildcards_DAG::Vertex nv = Self::s_dag.add_vertex(name, 0);
			  Self::s_dag.add_edge(ev, nv);
			}
		    }
		  
		}
	    }

	}

    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::parse_force_field_residues(rapidxml::xml_node<>* a_node)
    {
      rapidxml::xml_node<> *cur_node = NULL;
      for (cur_node = a_node->first_node(); cur_node; cur_node = cur_node->next_sibling())
	{
	  if (cur_node->type() == rapidxml::node_element)
	    {
	      std::string node_name((const char*)cur_node->name());
	      if(node_name.compare("Residue") == 0)
		{
		  std::string res_name = Self::get_value(cur_node, "name");
		  Self::parse_force_field_residue(res_name, cur_node);
		}
	    }

	}
      
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::parse_force_field_ss_types(rapidxml::xml_node<>* a_node)
    {
      rapidxml::xml_node<> *cur_node = NULL;
      for (cur_node = a_node->first_node(); cur_node; cur_node = cur_node->next_sibling())
	{
	  if (cur_node->type() == rapidxml::node_element)
	    {
	      std::string node_name((const char*)cur_node->name());
	      if(node_name.compare("Type") == 0)
		{
		  int index = Self::get_value(cur_node, "name", 0);
		  std::string name = Self::get_value(cur_node, "class");
		  FT a = Self::get_rational_value(cur_node, "coeff1", FT());
		  FT b = Self::get_rational_value(cur_node, "coeff2", FT());
		  FT c = Self::get_rational_value(cur_node, "coeff3", FT());
		  FT d = Self::get_rational_value(cur_node, "coeff4", FT());
		  Self::set_dihedral_coefficient(index, 0, a);
		  Self::set_dihedral_coefficient(index, 1, b);
		  Self::set_dihedral_coefficient(index, 2, c);
		  Self::set_dihedral_coefficient(index, 3, d);
		}
	    }

	}
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::parse_force_field_ss(rapidxml::xml_node<>* a_node)
    {
      rapidxml::xml_node<> *cur_node = NULL;
      for (cur_node = a_node->first_node(); cur_node; cur_node = cur_node->next_sibling())
	{
	  if (cur_node->type() == rapidxml::node_element)
	    {
	      std::string node_name((const char*)cur_node->name());
	      if(node_name.compare("Atom") == 0)
		{
		  unsigned pos = Self::get_value(cur_node, "position", 0) - 1;
		  int type = Self::get_value(cur_node, "type", 0);
		  while(Self::s_secondary_structure.size() <= pos)
		    Self::s_secondary_structure.push_back(0);
		  Self::s_secondary_structure[pos] = type;
		}
	    }

	}
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::parse_force_field_residue(const std::string& res_name, rapidxml::xml_node<>* a_node)
    {
      rapidxml::xml_node<> *cur_node = NULL;
      for (cur_node = a_node->first_node(); cur_node; cur_node = cur_node->next_sibling())
	{
	  if (cur_node->type() == rapidxml::node_element)
	    {
	      std::string node_name((const char*)cur_node->name());
	      if(node_name.compare("Atom") == 0)
		{
		  std::string atom_name = Self::get_value(cur_node, "name");
		  int atom_index = Self::get_value(cur_node, "type", int());
		  // Self::s_name_to_index.insert(std::make_pair(atom_name + "-" + res_name, atom_index));
		  Self::s_name_to_index.insert(std::make_pair(res_name + "-" + atom_name, atom_index));
		}
	    }

	}
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::parse_force_field_harmonic_bond_force(rapidxml::xml_node<>* a_node)
    {
      rapidxml::xml_node<> *cur_node = NULL;
      for (cur_node = a_node->first_node(); cur_node; cur_node = cur_node->next_sibling())
	{
	  if (cur_node->type() == rapidxml::node_element)
	    {
	      std::string node_name((const char*)cur_node->name());
	      if(node_name.compare("Bond") == 0)
		{
		  std::string p1 = Self::get_value(cur_node, "class1", std::string());
		  if(p1.compare("") == 0)
		    p1 = "*";		  
		  std::string p2 = Self::get_value(cur_node, "class2", std::string());
		  if(p2.compare("") == 0)
		    p2 = "*";
		  if(p2 < p1)
		    std::swap(p1, p2);
		  
		  FT length = Self::get_rational_value(cur_node, "length", FT());
		  FT k = Self::get_rational_value(cur_node, "k", FT());

		  Self::set_equilibrium_bond_length(p1, p2, length);
		  Self::set_bond_length_force_constant(p1, p2, k);
		}
	    }

	}

    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::parse_force_field_Urey_Bradley_force(rapidxml::xml_node<>* a_node)
    {
      rapidxml::xml_node<> *cur_node = NULL;
      for (cur_node = a_node->first_node(); cur_node; cur_node = cur_node->next_sibling())
	{
	  if (cur_node->type() == rapidxml::node_element)
	    {
	      std::string node_name((const char*)cur_node->name());
	      if(node_name.compare("Angle") == 0)
		{
		  std::string p1 = Self::get_value(cur_node, "class1", std::string());
		  if(p1.compare("") == 0)
		    p1 = "*";
		  
		  std::string p2 = Self::get_value(cur_node, "class2", std::string());
		  if(p2.compare("") == 0)
		    p2 = "*";
		  
		  std::string p3 = Self::get_value(cur_node, "class3", std::string());
		  if(p3.compare("") == 0)
		    p3 = "*";
		  
		  if(p3 < p1)
		    std::swap(p1, p3);

		  FT k = Self::get_rational_value(cur_node, "k", FT());
		  FT b0 = Self::get_rational_value(cur_node, "b0", FT());
		  
		  Self::set_equilibrium_Urey_Bradley(p1, p2, p3, b0);
		  Self::set_Urey_Bradley_force_constant(p1, p2, p3, k);

		}
	    }
	}
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::parse_force_field_harmonic_angle_force(rapidxml::xml_node<>* a_node)
    {
      rapidxml::xml_node<> *cur_node = NULL;
      for (cur_node = a_node->first_node(); cur_node; cur_node = cur_node->next_sibling())
	{
	  if (cur_node->type() == rapidxml::node_element)
	    {
	      std::string node_name((const char*)cur_node->name());
	      if(node_name.compare("Angle") == 0)
		{
		  std::string p1 = Self::get_value(cur_node, "class1", std::string());
		  if(p1.compare("") == 0)
		    p1 = "*";
		  
		  std::string p2 = Self::get_value(cur_node, "class2", std::string());
		  if(p2.compare("") == 0)
		    p2 = "*";
		  
		  std::string p3 = Self::get_value(cur_node, "class3", std::string());
		  if(p3.compare("") == 0)
		    p3 = "*";
		  
		  if(p3 < p1)
		    std::swap(p1, p3);

		  FT angle = Self::get_rational_value(cur_node, "angle", FT());
		  FT k = Self::get_rational_value(cur_node, "k", FT());
		  
		  Self::set_equilibrium_bond_angle(p1, p2, p3, angle);
		  Self::set_bond_angle_force_constant(p1, p2, p3, k);

		}
	    }
	}
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::parse_force_field_periodic_torsion_force(rapidxml::xml_node<>* a_node)
    {
      rapidxml::xml_node<> *cur_node = NULL;
      for (cur_node = a_node->first_node(); cur_node; cur_node = cur_node->next_sibling())
	{
	  if (cur_node->type() == rapidxml::node_element)
	    {
	      std::string node_name((const char*)cur_node->name());
	      if(node_name.compare("Proper") == 0 || node_name.compare("Improper") == 0)
		{
		  std::string p1 = Self::get_value(cur_node, "class1", std::string());
		  if(p1.compare("") == 0)
		    p1 = "*";
		  
		  std::string p2 = Self::get_value(cur_node, "class2", std::string());
		  if(p2.compare("") == 0)
		    p2 = "*";
		  
		  std::string p3 = Self::get_value(cur_node, "class3", std::string());
		  if(p3.compare("") == 0)
		    p3 = "*";
		  
		  std::string p4 = Self::get_value(cur_node, "class4", std::string());
		  if(p4.compare("") == 0)
		    p4 = "*";
		  
		  int n = 1;
		  std::ostringstream oss;
		  oss << "periodicity" << n;
		  bool b = Self::has_key(cur_node, oss.str());
		  do
		    {
		      std::ostringstream oss_periodicity;
		      oss_periodicity << "periodicity" << n;
		      int periodicity = Self::get_value(cur_node, oss_periodicity.str(), int());
		      
		      std::ostringstream oss_phase;
		      oss_phase << "phase" << n;
		      FT phase = Self::get_rational_value(cur_node, oss_phase.str(), FT());
		      
		      std::ostringstream oss_k;
		      oss_k << "k" << n;
		      FT k = Self::get_rational_value(cur_node, oss_k.str(), FT());
		  
		      if(node_name.compare("Proper") == 0)
			{
			  Self::set_equilibrium_torsion_angle(p1, p2, p3, p4, periodicity, phase);
			  Self::set_torsion_angle_force_constant(p1, p2, p3, p4, periodicity, k);
			}
		      else
			{
			  Self::set_equilibrium_improper_angle(p1, p2, p3, p4, periodicity, phase);
			  Self::set_improper_angle_force_constant(p1, p2, p3, p4, periodicity, k);
			}

		      n++;
		      std::ostringstream oss2;
		      oss2 << "periodicity" << n;
		      b = Self::has_key(cur_node, oss2.str());
		    }
		  while(b);
		}
	    }
	}
    }

    template <class CovalentStructure, class UnitSystemTraits, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits, GetParticleName, FT>::parse_force_field_cmap_force(rapidxml::xml_node<>* a_node)
    {
      rapidxml::xml_node<> *cur_node = NULL;
      for (cur_node = a_node->first_node(); cur_node; cur_node = cur_node->next_sibling())
	{
	  if (cur_node->type() == rapidxml::node_element)
	    {
	      std::string node_name((const char*)cur_node->name());
	      if(node_name.compare("Dihedrals") == 0)
		{
		  std::string p1 = Self::get_value(cur_node, "class1", std::string());
		  if(p1.compare("") == 0)
		    p1 = "*";
		  
		  std::string p2 = Self::get_value(cur_node, "class2", std::string());
		  if(p2.compare("") == 0)
		    p2 = "*";
		  
		  std::string p3 = Self::get_value(cur_node, "class3", std::string());
		  if(p3.compare("") == 0)
		    p3 = "*";
		  
		  std::string p4 = Self::get_value(cur_node, "class4", std::string());
		  if(p4.compare("") == 0)
		    p4 = "*";
		  
		  std::string p5 = Self::get_value(cur_node, "class5", std::string());
		  if(p5.compare("") == 0)
		    p5 = "*";
		  
		  std::string p6 = Self::get_value(cur_node, "class6", std::string());
		  if(p6.compare("") == 0)
		    p6 = "*";
		  
		  std::string p7 = Self::get_value(cur_node, "class7", std::string());
		  if(p7.compare("") == 0)
		    p7 = "*";
		  
		  std::string p8 = Self::get_value(cur_node, "class8", std::string());
		  if(p8.compare("") == 0)
		    p8 = "*";
		  
		  unsigned resolution = Self::get_value(cur_node, "resolution", int());

		  std::map<FT, std::map<FT, FT> > grid;
		  for(FT i = 0; i < resolution; i+= 1)
		    {
		      FT angle_i = i/resolution*2*CGAL_PI - CGAL_PI;
		      grid.insert(std::make_pair(angle_i, std::map<FT, FT>()));
		      for(unsigned j = 0; j < resolution; j++)
			{
			  FT angle_j = j/resolution*2*CGAL_PI - CGAL_PI;			  
			  std::ostringstream oss_grid;
			  oss_grid << "grid" << (i+1) << "-" << (j+1);
			  grid[angle_i][angle_j] = Self::get_rational_value(cur_node, oss_grid.str(), FT());
			}
		    }

		  Self::set_cmap_resolution(p1, p2, p3, p4, p5, p6, p7, p8, resolution);
		  Self::set_cmap_coefficients(p1, p2, p3, p4, p5, p6, p7, p8, grid); 
		  
		}
	    }
	}
    }


    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::parse_force_field_non_bonded_force(rapidxml::xml_node<>* a_node)
    {
      if(Self::has_key(a_node, "coulombscale"))
	{
	  FT coulomb = Self::get_rational_value(a_node, "coulombscale", FT());
	  Self::set_fudge_QQ_constant(coulomb);
	}
      if(Self::has_key(a_node, "coulomb14scale"))
	{
	  FT coulomb14 = Self::get_rational_value(a_node, "coulomb14scale", FT());
	  Self::set_fudge_QQ14_constant(coulomb14);
	}
      if(Self::has_key(a_node, "ljscale"))
	{
	  FT lj = Self::get_rational_value(a_node, "ljscale", FT());
	  Self::set_fudge_LJ_constant(lj);
	}
      if(Self::has_key(a_node, "lj14scale"))
	{
	  FT lj14 = Self::get_rational_value(a_node, "lj14scale", FT());
	  Self::set_fudge_LJ14_constant(lj14);
	}

      rapidxml::xml_node<> *cur_node = NULL;
      for (cur_node = a_node->first_node(); cur_node; cur_node = cur_node->next_sibling())
	{
	  if (cur_node->type() == rapidxml::node_element)
	    {
	      std::string node_name((const char*)cur_node->name());
	      if(node_name.compare("Atom") == 0)
		{
		  int index = Self::get_value(cur_node, "type", int());
		  FT charge = Self::get_rational_value(cur_node, "charge", FT());//*18.222615
		  FT sigma = Self::get_rational_value(cur_node, "sigma", FT());
		  FT epsilon = Self::get_rational_value(cur_node, "epsilon", FT());

		  Self::set_electrostatic_charge(index, charge);
		  Self::set_Lennard_Jones_epsilon_constant(index, epsilon);
		  Self::set_Lennard_Jones_sigma_constant(index, sigma);
		}
	      else if(node_name.compare("Pair") == 0)
		{
		  int index_1 = Self::get_value(cur_node, "type1", int());
		  std::string p1 = Self::s_index_to_type[index_1];
		  if(p1.compare("") == 0)
		    p1 = "*";
		  int index_2 = Self::get_value(cur_node, "type2", int());
		  std::string p2 = Self::s_index_to_type[index_2];
		  if(p2.compare("") == 0)
		    p2 = "*";
		  FT att = Self::get_rational_value(cur_node, "attractive", FT());
		  FT rep = Self::get_rational_value(cur_node, "repulsive", FT());
		  Self::set_Lennard_Jones_attractive_constant(p1, p2, att);
		  Self::set_Lennard_Jones_repulsive_constant(p1, p2, rep);
		}
	    }
	}
    }


    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    template <class Unit, class UnaryMap>
    Unit
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::find_parameter(const Covalent_structure& C, const Particle_rep& p, UnaryMap& map)
    {
      std::string name_p = GetParticleName()(C, p);
      if(Self::s_name_to_index.find(name_p) == Self::s_name_to_index.end())
	return 0;
      unsigned i = Self::s_name_to_index[name_p];
      std::string tp = Self::s_index_to_type[i];
      
      typename UnaryMap::iterator find_1 = map.find(tp);
      if(find_1 != map.end())
	return find_1->second;
      find_1 = map.find("*");
      if(find_1 != map.end())
	return find_1->second;

      return 0;
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    template <class Unit, class BinaryMap>
    Unit
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::find_parameter(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, BinaryMap& map)
    {
      std::string name_p = GetParticleName()(C, p);
      if(Self::s_name_to_index.find(name_p) == Self::s_name_to_index.end())
	return 0;
      unsigned i = Self::s_name_to_index[name_p];
      std::string tp = Self::s_index_to_type[i];
      
      std::string name_q = GetParticleName()(C, q);
      if(Self::s_name_to_index.find(name_q) == Self::s_name_to_index.end())
	return 0;
      unsigned j = Self::s_name_to_index[name_q];
      std::string tq = Self::s_index_to_type[j];
      
      std::vector<Unit> params;
      
      std::vector<typename BinaryMap::iterator> params_1;
      typename BinaryMap::iterator find_1 = map.find(tp);
      if(find_1 != map.end())
	params_1.push_back(find_1);
      find_1 = map.find("*");
      if(find_1 != map.end())
	params_1.push_back(find_1);

      for(unsigned i = 0; i < params_1.size(); i++)
	{
	  typename BinaryMap::mapped_type::iterator find_2 = params_1[i]->second.find(tq);
	  if(find_2 != params_1[i]->second.end())
	    params.push_back(find_2->second);
	  find_2 = params_1[i]->second.find("*");
	  if(find_2 != params_1[i]->second.end())
	    params.push_back(find_2->second);
	}

      
      assert(params.size() <= 1);
      if(params.empty())
	return 0;
      else
	return params[0];
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    template <class Unit, class TernaryMap>
    Unit
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::find_parameter(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, TernaryMap& map)
    {
      std::string name_p = GetParticleName()(C, p);
      if(Self::s_name_to_index.find(name_p) == Self::s_name_to_index.end())
	return 0;
      unsigned i = Self::s_name_to_index[name_p];
      std::string tp = Self::s_index_to_type[i];
      
      std::string name_q = GetParticleName()(C, q);
      if(Self::s_name_to_index.find(name_q) == Self::s_name_to_index.end())
	return 0;
      unsigned j = Self::s_name_to_index[name_q];
      std::string tq = Self::s_index_to_type[j];
      
      std::string name_r = GetParticleName()(C, r);
      if(Self::s_name_to_index.find(name_r) == Self::s_name_to_index.end())
	return 0;
      unsigned k = Self::s_name_to_index[name_r];
      std::string tr = Self::s_index_to_type[k];
      
      std::vector<Unit> params;
      
      std::vector<typename TernaryMap::iterator> params_1;
      typename TernaryMap::iterator find_1 = map.find(tp);
      if(find_1 != map.end())
	params_1.push_back(find_1);
      find_1 = map.find("*");
      if(find_1 != map.end())
	params_1.push_back(find_1);

      for(unsigned i = 0; i < params_1.size(); i++)
	{
	  std::vector<typename TernaryMap::mapped_type::iterator> params_2;
	  typename TernaryMap::mapped_type::iterator find_2 = params_1[i]->second.find(tq);
	  if(find_2 != params_1[i]->second.end())
	    params_2.push_back(find_2);
	  find_2 = params_1[i]->second.find("*");
	  if(find_2 != params_1[i]->second.end())
	    params_2.push_back(find_2);


	  for(unsigned j = 0; j < params_2.size(); j++)
	    {
	      typename TernaryMap::mapped_type::mapped_type::iterator find_3 = params_2[j]->second.find(tr);
	      if(find_3 != params_2[j]->second.end())
		params.push_back(find_3->second);
	      find_3 = params_2[j]->second.find("*");
	      if(find_3 != params_2[j]->second.end())
		params.push_back(find_3->second);	  
	    }
	  
	}

      
      assert(params.size() <= 1);
      if(params.empty())
	return 0;
      else
	return params[0];
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    template <class QuinternaryMap>
    const typename QuinternaryMap::mapped_type::mapped_type::mapped_type::mapped_type*
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::find_parameter(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t, QuinternaryMap& map)
    {
      std::string name_p = GetParticleName()(C, p);
      if(Self::s_name_to_index.find(name_p) == Self::s_name_to_index.end())
	return NULL;
      unsigned i = Self::s_name_to_index[name_p];
      std::string tp = Self::s_index_to_type[i];
      std::string name_q = GetParticleName()(C, q);
      if(Self::s_name_to_index.find(name_q) == Self::s_name_to_index.end())
	return NULL;
      unsigned j = Self::s_name_to_index[name_q];
      std::string tq = Self::s_index_to_type[j];
      std::string name_r = GetParticleName()(C, r);
      if(Self::s_name_to_index.find(name_r) == Self::s_name_to_index.end())
	return NULL;
      unsigned k = Self::s_name_to_index[name_r];
      std::string tr = Self::s_index_to_type[k];
      std::string name_t = GetParticleName()(C, t);
      if(Self::s_name_to_index.find(name_t) == Self::s_name_to_index.end())
	return NULL;
      unsigned l = Self::s_name_to_index[name_t];
      std::string tt = Self::s_index_to_type[l];

      std::vector<const typename QuinternaryMap::mapped_type::mapped_type::mapped_type::mapped_type*> params;
      
      std::vector<typename QuinternaryMap::iterator> params_1;
      typename QuinternaryMap::iterator find_1 = map.find(tp);
      if(find_1 != map.end())
	params_1.push_back(find_1);
      find_1 = map.find("*");
      if(find_1 != map.end())
	params_1.push_back(find_1);

      for(unsigned i = 0; i < params_1.size(); i++)
	{
	  std::vector<typename QuinternaryMap::mapped_type::iterator> params_2;
	  typename QuinternaryMap::mapped_type::iterator find_2 = params_1[i]->second.find(tq);
	  if(find_2 != params_1[i]->second.end())
	    params_2.push_back(find_2);
	  find_2 = params_1[i]->second.find("*");
	  if(find_2 != params_1[i]->second.end())
	    params_2.push_back(find_2);

	  
	  for(unsigned j = 0; j < params_2.size(); j++)
	    {
	      std::vector<typename QuinternaryMap::mapped_type::mapped_type::iterator> params_3;
	      typename QuinternaryMap::mapped_type::mapped_type::iterator find_3 = params_2[j]->second.find(tr);
	      if(find_3 != params_2[j]->second.end())
		params_3.push_back(find_3);
	      find_3 = params_2[j]->second.find("*");
	      if(find_3 != params_2[j]->second.end())
		params_3.push_back(find_3);

	      for(unsigned k = 0; k < params_3.size(); k++)
		{
		  typename QuinternaryMap::mapped_type::mapped_type::mapped_type::iterator find_4 = params_3[k]->second.find(tt);
		  if(find_4 != params_3[k]->second.end())
		    params.push_back(&find_4->second);
		  find_4 = params_3[k]->second.find("*");
		  if(find_4 != params_3[k]->second.end())
		    params.push_back(&find_4->second);  
		}
	    }
	}

      //assert(params.size() <= 1);
      if(params.empty())
	return NULL;
      else
	return params[0];
    }

    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    bool
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::load(unsigned verbose, std::ostream& out)
    {

      if(verbose > 0)
	out << "Force Field Parameters Loader statistics :" << std::endl;
      Self::parse_force_field(verbose, out);

      return true;
    }
      

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    bool
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::check_options(std::string& message)const
    {
      std::ostringstream oss;
      oss << "Error: ";
      if(Self::s_file_name.compare("") == 0)
	{
	  oss << " You have to provide an input file name.";
	  message = oss.str();
	  return false;
	}
      else
	{
	  std::ifstream in(Self::s_file_name.c_str());
	  if(!in.is_open())
	    {
	      oss << "Cannot open " << Self::s_file_name << " .";
	      message = oss.str();
	      return false;
	    }
	  in.close();
	}

      return true;

    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    std::string
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::get_output_prefix(void)const
    {
      boost::filesystem::path path(Self::s_file_name);
      std::ostringstream prefix_oss;
      prefix_oss << "_parameters_filename_"  << path.stem().string() << "_";
      return prefix_oss.str();
    }

    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    std::string
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::get_name(void)const
    {
      return "SBL::IO::T_Potential_energy_parameters";
    }
    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    set_file_name(const std::string& file_name)
    {
      Self::s_file_name = file_name;
    }
    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    set_is_nanometer(bool is_nanometer)
    {
      Self::s_is_nanometer = is_nanometer;
    }
    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    set_is_kilojoule(bool is_kilojoule)
    {
      Self::s_is_kilojoule = is_kilojoule;
    }
    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    set_is_degree(bool is_degree)
    {
      Self::s_is_degree = is_degree;
    }
    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    set_is_coulomb(bool is_coulomb)
    {
      Self::s_is_coulomb = is_coulomb;
    }
    
    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    set_ignore_1_3_interactions(bool ignore_angles)
    {
      Self::s_ignore_1_3_interactions = ignore_angles;
    }
    
    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    bool
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    ignore_1_3_interactions(void)
    {
      return Self::s_ignore_1_3_interactions;
    }
    
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename UnitSystemTraits::Length_quantity
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    get_equilibrium_bond_length(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q)
    {
      typename UnitSystemTraits::Length_quantity val = Self::find_parameter<typename UnitSystemTraits::Length_quantity>(C, p, q, Self::s_equilibrium_bond_length);
      if(UnitSystemTraits::value(val) == 0)
	return Self::find_parameter<typename UnitSystemTraits::Length_quantity>(C, q, p, Self::s_equilibrium_bond_length);
      else
	return val;
    }
      
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename UnitSystemTraits::Bond_force_constant_quantity
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    get_bond_length_force_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q)
    {
      typename UnitSystemTraits::Bond_force_constant_quantity val = Self::find_parameter<typename UnitSystemTraits::Bond_force_constant_quantity>(C, p, q, Self::s_bond_length_force_constant);
      if(UnitSystemTraits::value(val) == 0)
	return Self::find_parameter<typename UnitSystemTraits::Bond_force_constant_quantity>(C, q, p, Self::s_bond_length_force_constant);
      else
	return val;
    }
      
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename UnitSystemTraits::Angle_quantity
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    get_equilibrium_bond_angle(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r)
    {
      typename UnitSystemTraits::Angle_quantity val = Self::find_parameter<typename UnitSystemTraits::Angle_quantity>(C, p, q, r, Self::s_equilibrium_bond_angle);
      if(UnitSystemTraits::value(val) == 0)
	return Self::find_parameter<typename UnitSystemTraits::Angle_quantity>(C, r, q, p, Self::s_equilibrium_bond_angle);
      else
	return val;
    }
      
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename UnitSystemTraits::Angle_force_constant_quantity
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    get_bond_angle_force_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r)
    {
      typename UnitSystemTraits::Angle_force_constant_quantity val = Self::find_parameter<typename UnitSystemTraits::Angle_force_constant_quantity>(C, p, q, r, Self::s_bond_angle_force_constant);
      if(UnitSystemTraits::value(val) == 0)
	return Self::find_parameter<typename UnitSystemTraits::Angle_force_constant_quantity>(C, r, q, p, Self::s_bond_angle_force_constant);
      else
	return val;
    }
      
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename UnitSystemTraits::Length_quantity
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    get_equilibrium_Urey_Bradley(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r)
    {
      typename UnitSystemTraits::Length_quantity val = Self::find_parameter<typename UnitSystemTraits::Length_quantity>(C, p, q, r, Self::s_equilibrium_Urey_Bradley);
      if(UnitSystemTraits::value(val) == 0)
	return Self::find_parameter<typename UnitSystemTraits::Length_quantity>(C, r, q, p, Self::s_equilibrium_Urey_Bradley);
      else
	return val;
    }
      
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename UnitSystemTraits::Bond_force_constant_quantity
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    get_Urey_Bradley_force_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r)
    {
      typename UnitSystemTraits::Bond_force_constant_quantity val = Self::find_parameter<typename UnitSystemTraits::Bond_force_constant_quantity>(C, p, q, r, Self::s_Urey_Bradley_force_constant);
      if(UnitSystemTraits::value(val) == 0)
	return Self::find_parameter<typename UnitSystemTraits::Bond_force_constant_quantity>(C, r, q, p, Self::s_Urey_Bradley_force_constant);
      else
	return val;
    }
      
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    const std::map<unsigned, typename UnitSystemTraits::Angle_quantity>*
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    get_equilibrium_torsion_angles(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t)
    {
      const std::map<unsigned, typename UnitSystemTraits::Angle_quantity>* params = Self::find_parameter(C, p, q, r, t, Self::s_equilibrium_torsion_angle);
      if(params == NULL)
	return Self::find_parameter(C, t, r, q, p, Self::s_equilibrium_torsion_angle);
      else
	return params;
    }
      
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    const std::map<unsigned, typename UnitSystemTraits::Molar_energy_quantity>*
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    get_torsion_angle_force_constants(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t)
    {
      const std::map<unsigned, typename UnitSystemTraits::Molar_energy_quantity>* params = Self::find_parameter(C, p, q, r, t, Self::s_torsion_angle_force_constant);
      if(params == NULL)
	return Self::find_parameter(C, t, r, q, p,Self::s_torsion_angle_force_constant);
      else
	return params;
    }
      
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename UnitSystemTraits::Angle_quantity
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    get_equilibrium_improper_angle(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t)
    {
      const std::map<unsigned, typename UnitSystemTraits::Angle_quantity>* params = Self::find_parameter(C, p, q, r, t, Self::s_equilibrium_improper_angle);
      if(params == NULL)
	return 0;
      else
	return params->begin()->second;
    }
      
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename UnitSystemTraits::Angle_force_constant_quantity
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    get_improper_angle_force_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t)
    {
      const std::map<unsigned, typename UnitSystemTraits::Angle_force_constant_quantity>* params = Self::find_parameter(C, p, q, r, t, s_improper_angle_force_constant);
      if(params == NULL)
	return 0;
      else
	return params->begin()->second;
    }
      
    template <class CovalentStructure, class UnitSystemTraits, class GetParticleName, class FT>
    unsigned
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits, GetParticleName, FT>::
    get_cmap_resolution(const Covalent_structure& C, const Particle_rep& p1, const Particle_rep& p2, const Particle_rep& p3, const Particle_rep& p4, const Particle_rep& q1, const Particle_rep& q2, const Particle_rep& q3, const Particle_rep& q4)
    {
      std::vector<std::string> names(8, "");
      
      std::string name = GetParticleName()(C, p1);
      if(Self::s_name_to_index.find(name) == Self::s_name_to_index.end())
	return 1;
      unsigned i = Self::s_name_to_index[name];
      names[0] = Self::s_index_to_type[i];

      
      name = GetParticleName()(C, p2);
      if(Self::s_name_to_index.find(name) == Self::s_name_to_index.end())
	return 1;
      i = Self::s_name_to_index[name];
      names[1] = Self::s_index_to_type[i];

      
      name = GetParticleName()(C, p3);
      if(Self::s_name_to_index.find(name) == Self::s_name_to_index.end())
	return 1;
      i = Self::s_name_to_index[name];
      names[2] = Self::s_index_to_type[i];

      
      name = GetParticleName()(C, p4);
      if(Self::s_name_to_index.find(name) == Self::s_name_to_index.end())
	return 1;
      i = Self::s_name_to_index[name];
      names[3] = Self::s_index_to_type[i];

      
      name = GetParticleName()(C, q1);
      if(Self::s_name_to_index.find(name) == Self::s_name_to_index.end())
	return 1;
      i = Self::s_name_to_index[name];
      names[4] = Self::s_index_to_type[i];

      
      name = GetParticleName()(C, q2);
      if(Self::s_name_to_index.find(name) == Self::s_name_to_index.end())
	return 1;
      i = Self::s_name_to_index[name];
      names[5] = Self::s_index_to_type[i];

      
      name = GetParticleName()(C, q3);
      if(Self::s_name_to_index.find(name) == Self::s_name_to_index.end())
	return 1;
      i = Self::s_name_to_index[name];
      names[6] = Self::s_index_to_type[i];
      
      name = GetParticleName()(C, q4);
      if(Self::s_name_to_index.find(name) == Self::s_name_to_index.end())
	return 1;
      i = Self::s_name_to_index[name];
      names[7] = Self::s_index_to_type[i];

      
      typename CMap_resolution_map_8::iterator find1 = Self::s_cmap_resolutions.find(names[0]);
      if(find1 == Self::s_cmap_resolutions.end())
	return 1;
      
      typename CMap_resolution_map_7::iterator find2 = find1->second.find(names[1]);
      if(find2 == find1->second.end())
	return 1;
      
      typename CMap_resolution_map_6::iterator find3 = find2->second.find(names[2]);
      if(find3 == find2->second.end())
	return 1;
      
      typename CMap_resolution_map_5::iterator find4 = find3->second.find(names[3]);
      if(find4 == find3->second.end())
	return 1;
      
      typename CMap_resolution_map_4::iterator find5 = find4->second.find(names[4]);
      if(find5 == find4->second.end())
	return 1;
      
      typename CMap_resolution_map_3::iterator find6 = find5->second.find(names[5]);
      if(find6 == find5->second.end())
	return 1;
      
      typename CMap_resolution_map_2::iterator find7 = find6->second.find(names[6]);
      if(find7 == find6->second.end())
	return 1;
      
      typename CMap_resolution_map_1::iterator find8 = find7->second.find(names[7]);
      if(find8 == find7->second.end())
	return 1;

      return find8->second;
    }
      
    template <class CovalentStructure, class UnitSystemTraits, class GetParticleName, class FT>
    const typename T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits, GetParticleName, FT>::CMap_coefficients_map*
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits, GetParticleName, FT>::
    get_cmap_coefficients(const Covalent_structure& C, const Particle_rep& p1, const Particle_rep& p2, const Particle_rep& p3, const Particle_rep& p4, const Particle_rep& q1, const Particle_rep& q2, const Particle_rep& q3, const Particle_rep& q4)
    {
      std::vector<std::string> names(8, "");
      
      std::string name = GetParticleName()(C, p1);
      if(Self::s_name_to_index.find(name) == Self::s_name_to_index.end())
	return NULL;
      unsigned i = Self::s_name_to_index[name];
      names[0] = Self::s_index_to_type[i];

      
      name = GetParticleName()(C, p2);
      if(Self::s_name_to_index.find(name) == Self::s_name_to_index.end())
	return NULL;
      i = Self::s_name_to_index[name];
      names[1] = Self::s_index_to_type[i];

      
      name = GetParticleName()(C, p3);
      if(Self::s_name_to_index.find(name) == Self::s_name_to_index.end())
	return NULL;
      i = Self::s_name_to_index[name];
      names[2] = Self::s_index_to_type[i];

      
      name = GetParticleName()(C, p4);
      if(Self::s_name_to_index.find(name) == Self::s_name_to_index.end())
	return NULL;
      i = Self::s_name_to_index[name];
      names[3] = Self::s_index_to_type[i];

      
      name = GetParticleName()(C, q1);
      if(Self::s_name_to_index.find(name) == Self::s_name_to_index.end())
	return NULL;
      i = Self::s_name_to_index[name];
      names[4] = Self::s_index_to_type[i];

      
      name = GetParticleName()(C, q2);
      if(Self::s_name_to_index.find(name) == Self::s_name_to_index.end())
	return NULL;
      i = Self::s_name_to_index[name];
      names[5] = Self::s_index_to_type[i];

      
      name = GetParticleName()(C, q3);
      if(Self::s_name_to_index.find(name) == Self::s_name_to_index.end())
	return NULL;
      i = Self::s_name_to_index[name];
      names[6] = Self::s_index_to_type[i];
      
      name = GetParticleName()(C, q4);
      if(Self::s_name_to_index.find(name) == Self::s_name_to_index.end())
	return NULL;
      i = Self::s_name_to_index[name];
      names[7] = Self::s_index_to_type[i];

      
      typename CMap_coefficients_map_8::iterator find1 = Self::s_cmap_coefficients.find(names[0]);
      if(find1 == Self::s_cmap_coefficients.end())
	return NULL;
      
      typename CMap_coefficients_map_7::iterator find2 = find1->second.find(names[1]);
      if(find2 == find1->second.end())
	return NULL;
      
      typename CMap_coefficients_map_6::iterator find3 = find2->second.find(names[2]);
      if(find3 == find2->second.end())
	return NULL;
      
      typename CMap_coefficients_map_5::iterator find4 = find3->second.find(names[3]);
      if(find4 == find3->second.end())
	return NULL;
      
      typename CMap_coefficients_map_4::iterator find5 = find4->second.find(names[4]);
      if(find5 == find4->second.end())
	return NULL;
      
      typename CMap_coefficients_map_3::iterator find6 = find5->second.find(names[5]);
      if(find6 == find5->second.end())
	return NULL;
      
      typename CMap_coefficients_map_2::iterator find7 = find6->second.find(names[6]);
      if(find7 == find6->second.end())
	return NULL;
      
      typename CMap_coefficients_map_1::iterator find8 = find7->second.find(names[7]);
      if(find8 == find7->second.end())
	return NULL;

      return &find8->second;
    }
      
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename UnitSystemTraits::Molar_energy_quantity
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    get_dihedral_coefficient(const Covalent_structure& C, const Particle_rep& p, unsigned i)
    {
      assert(i < 4);
      return Self::s_dihedral_coefficients[Self::s_secondary_structure[p] ][i];
    }
      
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename UnitSystemTraits::LJ_6_quantity
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    get_Lennard_Jones_attractive_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q)
    {            
      if(Self::s_ignore_1_3_interactions && C.are_1_3(p, q))
	return 0;
      
      std::string name_p = GetParticleName()(C, p);
      if(Self::s_name_to_index.find(name_p) == Self::s_name_to_index.end())
	return 0;
      unsigned i = Self::s_name_to_index[name_p];
      std::string name_q = GetParticleName()(C, q);
      if(Self::s_name_to_index.find(name_q) == Self::s_name_to_index.end())
	return 0;
      unsigned j = Self::s_name_to_index[name_q];
      
      if(Self::s_Lennard_Jones_sigma_constants.find(i) != Self::s_Lennard_Jones_sigma_constants.end() &&
	 UnitSystemTraits::value(Self::s_Lennard_Jones_sigma_constants[i]) > 0 &&
	 Self::s_Lennard_Jones_sigma_constants.find(j) != Self::s_Lennard_Jones_sigma_constants.end() &&
	 UnitSystemTraits::value(Self::s_Lennard_Jones_sigma_constants[j]) > 0)
	{
	  //The attractive term is set to -4*sigma^6
	  typename UnitSystemTraits::Length_quantity v = 0.5*(Self::s_Lennard_Jones_sigma_constants[i] + Self::s_Lennard_Jones_sigma_constants[j]);
	  auto v2 = v*v;
	  return -4.*v2*v2*v2;
	}
      
      typename UnitSystemTraits::LJ_6_quantity val = Self::find_parameter<typename UnitSystemTraits::LJ_6_quantity>(C, p, q, Self::s_Lennard_Jones_attractive_constants);
      if(UnitSystemTraits::value(val) == 0)
	val = Self::find_parameter<typename UnitSystemTraits::LJ_6_quantity>(C, q, p, Self::s_Lennard_Jones_attractive_constants);
      return val;
    }
      
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename UnitSystemTraits::LJ_12_quantity
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    get_Lennard_Jones_repulsive_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q)
    {
      if(Self::s_ignore_1_3_interactions && C.are_1_3(p, q))
	return 0;
      
      std::string name_p = GetParticleName()(C, p);
      if(Self::s_name_to_index.find(name_p) == Self::s_name_to_index.end())
	return 0;
      unsigned i = Self::s_name_to_index[name_p];
      std::string name_q = GetParticleName()(C, q);
      if(Self::s_name_to_index.find(name_q) == Self::s_name_to_index.end())
	return 0;
      unsigned j = Self::s_name_to_index[name_q];

      if(Self::s_Lennard_Jones_sigma_constants.find(i) != Self::s_Lennard_Jones_sigma_constants.end() &&
	 UnitSystemTraits::value(Self::s_Lennard_Jones_sigma_constants[i]) > 0 &&
	 Self::s_Lennard_Jones_sigma_constants.find(j) != Self::s_Lennard_Jones_sigma_constants.end() &&
	 UnitSystemTraits::value(Self::s_Lennard_Jones_sigma_constants[j]) > 0)
	{
	  //The repulsive term is set to 4*sigma^12
	  typename UnitSystemTraits::Length_quantity v = 0.5*(Self::s_Lennard_Jones_sigma_constants[i] + Self::s_Lennard_Jones_sigma_constants[j]);
	  auto v2 = v*v;
	  typename UnitSystemTraits::LJ_6_quantity v6 = v2*v2*v2;
	  typename UnitSystemTraits::LJ_12_quantity v12 = 4.*v6*v6;
	  return v12;
	  
	}
      
      typename UnitSystemTraits::LJ_12_quantity val = Self::find_parameter<typename UnitSystemTraits::LJ_12_quantity>(C, p, q, Self::s_Lennard_Jones_repulsive_constants);
      if(UnitSystemTraits::value(val) == 0)
	val = Self::find_parameter<typename UnitSystemTraits::LJ_12_quantity>(C, q, p, Self::s_Lennard_Jones_repulsive_constants);
      return val;
    }
      
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename UnitSystemTraits::Molar_energy_quantity
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    get_Lennard_Jones_epsilon_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q)
    {
      if(Self::s_ignore_1_3_interactions && C.are_1_3(p, q))
	return 0;
	 
      std::string name_p = GetParticleName()(C, p);
      unsigned i1 = Self::s_name_to_index[name_p];
      if(Self::s_name_to_index.find(name_p) == Self::s_name_to_index.end())
	return 0;
      std::string name_q = GetParticleName()(C, q);
      if(Self::s_name_to_index.find(name_q) == Self::s_name_to_index.end())
	return 0;
      unsigned i2 = Self::s_name_to_index[name_q];
      if(Self::s_Lennard_Jones_epsilon_constants.find(i1) != Self::s_Lennard_Jones_epsilon_constants.end() &&
	 Self::s_Lennard_Jones_epsilon_constants.find(i2) != Self::s_Lennard_Jones_epsilon_constants.end())
	{
	  typename UnitSystemTraits::Molar_energy_quantity eps = CGAL::sqrt(UnitSystemTraits::value(Self::s_Lennard_Jones_epsilon_constants[i1])*UnitSystemTraits::value(Self::s_Lennard_Jones_epsilon_constants[i2]))*UnitSystemTraits::energy_unit/UnitSystemTraits::amount_unit;
	  if(C.are_1_4(p, q))
	    eps *= Self::s_fudge_LJ14_constant;
	  else
	    eps *= Self::s_fudge_LJ_constant;
	  return eps;
	}
      else
	{
	  typename UnitSystemTraits::Molar_energy_quantity eps = 1.*Self::get_input_molar_energy_unit();
	  if(C.are_1_4(p, q))
	    eps *= Self::s_fudge_LJ14_constant;
	  else
	    eps *= Self::s_fudge_LJ_constant;
	  return eps;
	}
    }
      
    template <class CovalentStructure, class UnitSystemTraits,  class GetParticleName, class FT>
    typename UnitSystemTraits::Charge_quantity
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits,  GetParticleName, FT>::
    get_electrostatic_charge(const Covalent_structure& C, const Particle_rep& p)
    {      
      std::string name_p = GetParticleName()(C, p);
      if(Self::s_name_to_index.find(name_p) == Self::s_name_to_index.end())
	return 0.*Self::get_input_charge_unit();
      unsigned index = Self::s_name_to_index[name_p];
      return Self::s_electrostatic_charges[index];
    }
      
    template <class CovalentStructure, class UnitSystemTraits, class GetParticleName, class FT>
    typename UnitSystemTraits::Dielectric_constant_quantity
    T_Potential_energy_parameters<CovalentStructure, UnitSystemTraits, GetParticleName, FT>::
    get_dielectric_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q)
    {      
      if(Self::s_ignore_1_3_interactions && C.are_1_3(p, q))
	return 0;
      
      auto eps = 1.*UnitSystemTraits::charge_unit*UnitSystemTraits::charge_unit/UnitSystemTraits::length_unit/UnitSystemTraits::energy_unit*UnitSystemTraits::amount_unit;
      if(C.are_1_4(p, q))
	eps /= Self::s_fudge_QQ14_constant;
      else
        eps *= Self::s_fudge_QQ_constant;
      return eps;
    }

  }//end namespace IO

}//end namespace SBL

#endif
