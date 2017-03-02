#ifndef _SBL_IO_POTENTIAL_ENERGY_PARAMETERS_HPP_
#define _SBL_IO_POTENTIAL_ENERGY_PARAMETERS_HPP_


#ifndef _SBL_IO_LOADER_BASE_HPP_
#include <SBL/IO/Loader_base.hpp>
#endif

#ifndef _SBL_CADS_DIRECTED_ACYCLIC_GRAPH_WITH_LAYERS_HPP_
#include <SBL/CADS/Directed_acyclic_graph_with_layers.hpp>
#endif

#ifndef _BOOST_REGEX_HPP_
#define _BOOST_REGEX_HPP_
#include <boost/regex.hpp>
#endif

#ifndef _LIBXML_PARSER_H_
#define _LIBXML_PARSER_H_
#include <libxml/parser.h>
#endif

#ifndef _LIBXML_TREE_H_
#define _LIBXML_TREE_H_
#include <libxml/tree.h>
#endif

//Problems : names given in the atomic description are not the correct
//ones. However, they give a mapping to the correct names in residues
//through their index.

//Problems : some atom names are same as the elements. Example : N, O,
//C on the backbone

//Indices are mapped with atom names. Atom types are associated to
//several indices, so to several atom names. We need a map from atom
//name to index, then from to index to atom type.

namespace SBL
{
  namespace IO
  {

    //List of classes
    template <class CovalentStructure>
    class T_Get_particle_name_default;
    
    template <class CovalentStructure, class GetParticleName, class FT>
    class T_Potential_energy_parameters;
    
    template <class CovalentStructure>
    class T_Get_particle_name_default
    {
    public:
      std::string operator()(const CovalentStructure& C, typename CovalentStructure::Particle_rep p)const
      {
	std::ostringstream oss;
	oss << C.get_graph()[p];
	return oss.str();
      }
    };

    
    template <class CovalentStructure, class GetParticleName = T_Get_particle_name_default<CovalentStructure>, class FT = double>
    class T_Potential_energy_parameters : public SBL::IO::Loader_base
    {

    public:

      typedef T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>     Self;

      typedef SBL::IO::Loader_base                                     Base;

      class Str_equal
      {
      public:
	inline bool operator()(const std::string& s1, const std::string& s2)const{return s1.compare(s2) == 0;}
      };

      typedef CovalentStructure                                        Covalent_structure;

      typedef typename CovalentStructure::Particle_rep                 Particle_rep;
      
      typedef std::map<unsigned, std::string>              Index_to_type_map;
      
      typedef std::map<std::string, unsigned>              Name_to_index_map;
      
      typedef std::map<std::string, FT>                    Unary_parameters_map;
      
      typedef std::map<unsigned, FT>                       Unary_nonbonded_parameters_map;
      
      typedef std::map<std::string, Unary_parameters_map>  Binary_parameters_map;
      
      typedef std::map<std::string, Binary_parameters_map> Ternary_parameters_map;
      
      typedef std::vector<FT>                                 Unary_coefficients_parameters_map;
      
      typedef std::vector<Unary_coefficients_parameters_map>  Binary_coefficients_parameters_map;
      
      typedef std::map<unsigned, FT>                                  Unary_torsion_parameters_map;
      
      typedef std::map<std::string, Unary_torsion_parameters_map>     Binary_torsion_parameters_map;
      
      typedef std::map<std::string, Binary_torsion_parameters_map>    Ternary_torsion_parameters_map;
      
      typedef std::map<std::string, Ternary_torsion_parameters_map>   Quaternary_torsion_parameters_map;
      
      typedef std::map<std::string, Quaternary_torsion_parameters_map>Quinternary_torsion_parameters_map;
      
      typedef SBL::CADS::T_Directed_acyclic_graph_with_layers<std::string> Wildcards_DAG;
      
      //! \name Attributes
      //! @{
      
    private:

      //Input

      //! Input file name for this force field
      static std::string s_file_name;
      
      //Parameters

      //! Multiplicative factor for distance terms
      static FT s_metric_scale_factor;

      //! Tag for the unit for angles. If degree, convert them in radian
      static bool s_is_degree;
      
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
      static Binary_parameters_map s_equilibrium_bond_length;
      
      //! name rk_r/2 in Wales code
      static Binary_parameters_map s_bond_length_force_constant;
      
      //! For bond angle potential energy calculations
      static Ternary_parameters_map s_equilibrium_bond_angle;
      //! name rk_theta/2 in Wales code
      static Ternary_parameters_map s_bond_angle_force_constant;
      
      //! For torsion angle potential energy calculations
      static Quinternary_torsion_parameters_map s_equilibrium_torsion_angle;
      
      //! For torsion angle potential energy calculations
      static Quinternary_torsion_parameters_map s_torsion_angle_force_constant;
      
      //! For torsion angle potential energy calculations
      static Quinternary_torsion_parameters_map s_equilibrium_improper_angle;
      
      //! For torsion angle potential energy calculations
      static Quinternary_torsion_parameters_map s_improper_angle_force_constant;
      
      //! Defines the four coefficients for each secondary structure element.
      static Binary_coefficients_parameters_map s_dihedral_coefficients;
            
      //! For attractive vdW potential energy calculations
      static Binary_parameters_map s_Lennard_Jones_attractive_constants;
      
      //! For repulsive vdW potential energy calculations
      static Binary_parameters_map s_Lennard_Jones_repulsive_constants;
      
      //! For epsilon vdW potential energy calculations
      static Unary_nonbonded_parameters_map s_Lennard_Jones_epsilon_constants;
      
      //! For sigma vdW potential energy calculations
      static Unary_nonbonded_parameters_map s_Lennard_Jones_sigma_constants;
      
      //! fudge Lennard Jones constant
      static FT s_fudge_LJ_constant;
      
      //! electrostatic charges (default is 0 for all)
      static Unary_nonbonded_parameters_map s_electrostatic_charges;
      
      //! fudge screening factor constant
      static FT s_fudge_QQ_constant;
      
      //! sixth root of 2 constant
      static FT s_2_6_constant;

      static Wildcards_DAG s_dag;
      
      static inline void set_equilibrium_bond_length(const std::string& p1, const std::string& p2, const FT& v);
      
      static inline void set_bond_length_force_constant(const std::string& p1, const std::string& p2, const FT& v);
      
      static inline void set_equilibrium_bond_angle(const std::string& p1, const std::string& p2, const std::string& p3, const FT& v);
      
      static inline void set_bond_angle_force_constant(const std::string& p1, const std::string& p2, const std::string& p3, const FT& v);
            
      static inline void set_equilibrium_torsion_angle(const std::string& p1, const std::string& p2, const std::string& p3, const std::string& p4, unsigned n, const FT& v);
      
      static inline void set_torsion_angle_force_constant(const std::string& p1, const std::string& p2, const std::string& p3, const std::string& p4, unsigned n, const FT& v);
      
            
      static inline void set_equilibrium_improper_angle(const std::string& p1, const std::string& p2, const std::string& p3, const std::string& p4, unsigned n, const FT& v);
      
      static inline void set_improper_angle_force_constant(const std::string& p1, const std::string& p2, const std::string& p3, const std::string& p4, unsigned n, const FT& v);
      
      static inline void set_dihedral_coefficient(unsigned ss_rep, unsigned num_coeff, const FT& v);
      
      static inline void set_Lennard_Jones_attractive_constant(const std::string& p1, const std::string& p2, const FT& v);

      static inline void set_Lennard_Jones_repulsive_constant(const std::string& p1, const std::string& p2, const FT& v);

      static inline void set_Lennard_Jones_epsilon_constant(unsigned index, const FT& v);

      static inline void set_Lennard_Jones_sigma_constant(unsigned index, const FT& v);

      static inline void set_fudge_LJ_constant(const FT& v);

      static inline void set_electrostatic_charge(unsigned index, const FT& v);

      static inline void set_fudge_QQ_constant(const FT& v);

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
      static inline void set_metric_scale_factor(const FT& factor);

      //! If true, angles are assumed to be expressed in degree rather than radian.
      static inline void set_is_degree(bool is_degree);
      
      //! @}
      //! \name XML Parser
      //! @{
      
    private:  

      static inline std::string get_value(xmlNode* node, const std::string& key);

      static inline std::string get_value(xmlNode* node, const std::string& key, std::string);

      static inline int get_value(xmlNode* node, const std::string& key, int);

      static inline FT get_value(xmlNode* node, const std::string& key, FT);

      template <class UnaryMap>
      static inline void complete_missing_unary_parameters_values(UnaryMap& map, bool replace);
      
      template <class BinaryMap>
      static inline void complete_missing_binary_parameters_values(BinaryMap& map, bool replace);
      
      template <class TernaryMap>
      static inline void complete_missing_ternary_parameters_values(TernaryMap& map, bool replace);
      
      template <class QuinternaryMap>
      static inline void complete_missing_quinternary_parameters_values(QuinternaryMap& map, bool replace);
      
      template <class UnaryMap>
      static inline
      FT
      find_parameter(const Covalent_structure& C, const Particle_rep& p, UnaryMap& map);
      
      template <class BinaryMap>
      static inline
      FT
      find_parameter(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, BinaryMap& map);
      
      template <class TernaryMap>
      static inline
      FT
      find_parameter(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, TernaryMap& map);
      
      template <class QuinternaryMap>
      static inline
      const typename QuinternaryMap::mapped_type::mapped_type::mapped_type::mapped_type*
      find_parameter(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t, QuinternaryMap& map);
      
      static inline void parse_force_field(unsigned verbose, std::ostream& out);
      
      static inline void parse_force_field_parameter_type(xmlNode* a_node, unsigned verbose, std::ostream& out);
      
      static inline void parse_force_field_atom_types(xmlNode* a_node);
      
      static inline void parse_force_field_residues(xmlNode* a_node);
      
      static inline void parse_force_field_residue(const std::string& res_name, xmlNode* a_node);
      
      static inline void parse_force_field_ss_types(xmlNode* a_node);
      
      static inline void parse_force_field_ss(xmlNode* a_node);
      
      static inline void parse_force_field_harmonic_bond_force(xmlNode* a_node);
      
      static inline void parse_force_field_harmonic_angle_force(xmlNode* a_node);
      
      static inline void parse_force_field_periodic_torsion_force(xmlNode* a_node);
      
      static inline void parse_force_field_non_bonded_force(xmlNode* a_node);
      
      //! @}
      //! \name Accessors
      //! @{
      
    public:
            
      //Metric scale factor to apply to metric terms in energy functions.
      static inline const FT& get_metric_scale_factor(void);
      
      //For bond length potential energy calculations
      static inline FT get_equilibrium_bond_length(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q);
      
      //name rk_r/2 in Wales code
      static inline FT  get_bond_length_force_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q);
      
      //For bond angle potential energy calculations
      static inline FT  get_equilibrium_bond_angle(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r);
      
      //name rk_theta/2 in Wales code
      static inline FT  get_bond_angle_force_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r);
      //For torsion angle potential energy calculations
      static inline const std::map<unsigned, FT>* get_equilibrium_torsion_angles(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t);
      
      //name rk_theta/2 in Wales code
      static inline const std::map<unsigned, FT>* get_torsion_angle_force_constants(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t);
      
      //For improper angle potential energy calculations
      static inline FT get_equilibrium_improper_angle(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t);
      
      //name rk_theta/2 in Wales code
      static inline FT get_improper_angle_force_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t);
      
      //Defines the four coefficients for each secondary structure
      //element.
      static inline FT  get_dihedral_coefficient(const Covalent_structure& C, const Particle_rep& p, unsigned i);
      
      //For vdW potential energy calculations
      static inline FT  get_Lennard_Jones_attractive_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q);
      
      static inline FT  get_Lennard_Jones_repulsive_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q);  
      
      static inline FT  get_Lennard_Jones_epsilon_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q);  
      
      static inline FT  get_electrostatic_charge(const Covalent_structure& C, const Particle_rep& p);   
      
      static inline FT  get_electrostatic_epsilon_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q);      
      
      //! @}
      
    };//end struct T_Potential_energy_parameters

    //Implementation
      
    template <class CovalentStructure, class GetParticleName, class FT>
    std::string
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_file_name = "";
      
    template <class CovalentStructure, class GetParticleName, class FT>
    FT
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_metric_scale_factor = 1;
    
    template <class CovalentStructure, class GetParticleName, class FT>
    bool
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_is_degree = false; 
    
    template <class CovalentStructure, class GetParticleName, class FT>
    unsigned
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_nb_sse_types = 0;
        
    template <class CovalentStructure, class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::Index_to_type_map 
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_index_to_type;
        
    template <class CovalentStructure, class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::Name_to_index_map 
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_name_to_index;
        
    template <class CovalentStructure, class GetParticleName, class FT>
    std::vector<unsigned>
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_secondary_structure;
                  
    template <class CovalentStructure, class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::Binary_parameters_map
      T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_equilibrium_bond_length;
    
    template <class CovalentStructure, class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::Binary_parameters_map
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_bond_length_force_constant;
      
    template <class CovalentStructure, class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::Ternary_parameters_map
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_equilibrium_bond_angle;

    template <class CovalentStructure, class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::Ternary_parameters_map
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_bond_angle_force_constant;
    
    template <class CovalentStructure, class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::Quinternary_torsion_parameters_map
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_equilibrium_torsion_angle;

    template <class CovalentStructure, class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::Quinternary_torsion_parameters_map
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_torsion_angle_force_constant;
    
    template <class CovalentStructure, class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::Quinternary_torsion_parameters_map
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_equilibrium_improper_angle;

    template <class CovalentStructure, class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::Quinternary_torsion_parameters_map
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_improper_angle_force_constant;
            
    template <class CovalentStructure, class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::Binary_coefficients_parameters_map
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_dihedral_coefficients;

    template <class CovalentStructure, class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::Binary_parameters_map
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_Lennard_Jones_attractive_constants;
    
    template <class CovalentStructure, class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::Binary_parameters_map
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_Lennard_Jones_repulsive_constants;
    
    template <class CovalentStructure, class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::Unary_nonbonded_parameters_map
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_Lennard_Jones_epsilon_constants;
    
    template <class CovalentStructure, class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::Unary_nonbonded_parameters_map
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_Lennard_Jones_sigma_constants;
    
    template <class CovalentStructure, class GetParticleName, class FT>
    FT
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_fudge_LJ_constant = 1;
      
    template <class CovalentStructure, class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::Unary_nonbonded_parameters_map
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_electrostatic_charges;
    
    template <class CovalentStructure, class GetParticleName, class FT>
    FT
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_fudge_QQ_constant = 1;
    
    template <class CovalentStructure, class GetParticleName, class FT>
    FT
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_2_6_constant = CGAL::sqrt(2.)*CGAL::sqrt(2.)*CGAL::sqrt(2.);
    
    template <class CovalentStructure, class GetParticleName, class FT>
    typename T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::Wildcards_DAG
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_dag;
    
    template <class CovalentStructure, class GetParticleName, class FT>
    boost::program_options::options_description
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::add_options(void)const
    {

      boost::program_options::options_description options("Force Fields Parameters loader");
      options.add_options()
	("ff-parameters-filename",
	 boost::program_options::value<std::string>(&Self::s_file_name), 
	 "Force Fields parameters file name.")
	("ff-metric-scale",
	 boost::program_options::value<FT>(&Self::s_metric_scale_factor), 
	 "Metric scale factor applied to distances in energy calculation.")
	("ff-anlge-in-degree",
	 boost::program_options::value<bool>(&Self::s_is_degree)->default_value(false)->implicit_value(true), 
	 "Angle parameters specified in degree.");

      return options;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_equilibrium_bond_length(const std::string& p1, const std::string& p2, const FT& v)
    {
      //Ordering names so that we have a unique search to make.      
      typename Binary_parameters_map::iterator find1 = Self::s_equilibrium_bond_length.find(p1);

      if(find1 == Self::s_equilibrium_bond_length.end())
	find1 = Self::s_equilibrium_bond_length.insert(std::make_pair(p1, Unary_parameters_map())).first;

      find1->second[p2] = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_bond_length_force_constant(const std::string& p1, const std::string& p2, const FT& v)
    {      
      typename Binary_parameters_map::iterator find1 = Self::s_bond_length_force_constant.find(p1);

      if(find1 == Self::s_bond_length_force_constant.end())
	find1 = Self::s_bond_length_force_constant.insert(std::make_pair(p1, Unary_parameters_map())).first;

      find1->second[p2] = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_equilibrium_bond_angle(const std::string& p1, const std::string& p2, const std::string& p3, const FT& v)
    {
      typename Ternary_parameters_map::iterator find1 = Self::s_equilibrium_bond_angle.find(p1);

      if(find1 == Self::s_equilibrium_bond_angle.end())
	find1 = Self::s_equilibrium_bond_angle.insert(std::make_pair(p1, Binary_parameters_map())).first;

      typename Binary_parameters_map::iterator find2 = find1->second.find(p2);

      if(find2 == find1->second.end())
	find2 = find1->second.insert(std::make_pair(p2, Unary_parameters_map())).first;

      find2->second[p3] = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_bond_angle_force_constant(const std::string& p1, const std::string& p2, const std::string& p3, const FT& v)
    {
      typename Ternary_parameters_map::iterator find1 = Self::s_bond_angle_force_constant.find(p1);

      if(find1 == Self::s_bond_angle_force_constant.end())
	find1 = Self::s_bond_angle_force_constant.insert(std::make_pair(p1, Binary_parameters_map())).first;

      typename Binary_parameters_map::iterator find2 = find1->second.find(p2);

      if(find2 == find1->second.end())
	find2 = find1->second.insert(std::make_pair(p2, Unary_parameters_map())).first;

      find2->second[p3] = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_equilibrium_torsion_angle(const std::string& p1, const std::string& p2, const std::string& p3, const std::string& p4, unsigned n, const FT& v)
    {      
      typename Quinternary_torsion_parameters_map::iterator find1 = Self::s_equilibrium_torsion_angle.find(p1);

      if(find1 == Self::s_equilibrium_torsion_angle.end())
	find1 = Self::s_equilibrium_torsion_angle.insert(std::make_pair(p1, Quaternary_torsion_parameters_map())).first;

      typename Quaternary_torsion_parameters_map::iterator find2 = find1->second.find(p2);

      if(find2 == find1->second.end())
	find2 = find1->second.insert(std::make_pair(p2, Ternary_torsion_parameters_map())).first;

      typename Ternary_torsion_parameters_map::iterator find3 = find2->second.find(p3);

      if(find3 == find2->second.end())
	find3 = find2->second.insert(std::make_pair(p3, Binary_torsion_parameters_map())).first;

      typename Binary_torsion_parameters_map::iterator find4 = find3->second.find(p4);

      if(find4 == find3->second.end())
	find4 = find3->second.insert(std::make_pair(p4, Unary_torsion_parameters_map())).first;

      find4->second[n] = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_torsion_angle_force_constant(const std::string& p1, const std::string& p2, const std::string& p3, const std::string& p4, unsigned n, const FT& v)
    {
      typename Quinternary_torsion_parameters_map::iterator find1 = Self::s_torsion_angle_force_constant.find(p1);

      if(find1 == Self::s_torsion_angle_force_constant.end())
	find1 = Self::s_torsion_angle_force_constant.insert(std::make_pair(p1, Quaternary_torsion_parameters_map())).first;

      typename Quaternary_torsion_parameters_map::iterator find2 = find1->second.find(p2);

      if(find2 == find1->second.end())
	find2 = find1->second.insert(std::make_pair(p2, Ternary_torsion_parameters_map())).first;

      typename Ternary_torsion_parameters_map::iterator find3 = find2->second.find(p3);

      if(find3 == find2->second.end())
	find3 = find2->second.insert(std::make_pair(p3, Binary_torsion_parameters_map())).first;

      typename Binary_torsion_parameters_map::iterator find4 = find3->second.find(p4);

      if(find4 == find3->second.end())
	find4 = find3->second.insert(std::make_pair(p4, Unary_torsion_parameters_map())).first;

      find4->second[n] = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_equilibrium_improper_angle(const std::string& p1, const std::string& p2, const std::string& p3, const std::string& p4, unsigned n, const FT& v)
    {      
      typename Quinternary_torsion_parameters_map::iterator find1 = Self::s_equilibrium_improper_angle.find(p1);

      if(find1 == Self::s_equilibrium_improper_angle.end())
	find1 = Self::s_equilibrium_improper_angle.insert(std::make_pair(p1, Quaternary_torsion_parameters_map())).first;

      typename Quaternary_torsion_parameters_map::iterator find2 = find1->second.find(p2);

      if(find2 == find1->second.end())
	find2 = find1->second.insert(std::make_pair(p2, Ternary_torsion_parameters_map())).first;

      typename Ternary_torsion_parameters_map::iterator find3 = find2->second.find(p3);

      if(find3 == find2->second.end())
	find3 = find2->second.insert(std::make_pair(p3, Binary_torsion_parameters_map())).first;

      typename Binary_torsion_parameters_map::iterator find4 = find3->second.find(p4);

      if(find4 == find3->second.end())
	find4 = find3->second.insert(std::make_pair(p4, Unary_torsion_parameters_map())).first;

      find4->second[n] = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_improper_angle_force_constant(const std::string& p1, const std::string& p2, const std::string& p3, const std::string& p4, unsigned n, const FT& v)
    {
      typename Quinternary_torsion_parameters_map::iterator find1 = Self::s_improper_angle_force_constant.find(p1);

      if(find1 == Self::s_improper_angle_force_constant.end())
	find1 = Self::s_improper_angle_force_constant.insert(std::make_pair(p1, Quaternary_torsion_parameters_map())).first;

      typename Quaternary_torsion_parameters_map::iterator find2 = find1->second.find(p2);

      if(find2 == find1->second.end())
	find2 = find1->second.insert(std::make_pair(p2, Ternary_torsion_parameters_map())).first;

      typename Ternary_torsion_parameters_map::iterator find3 = find2->second.find(p3);

      if(find3 == find2->second.end())
	find3 = find2->second.insert(std::make_pair(p3, Binary_torsion_parameters_map())).first;

      typename Binary_torsion_parameters_map::iterator find4 = find3->second.find(p4);

      if(find4 == find3->second.end())
	find4 = find3->second.insert(std::make_pair(p4, Unary_torsion_parameters_map())).first;

      find4->second[n] = v;
    }


    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_dihedral_coefficient(unsigned ss_rep, unsigned num_coeff, const FT& v)
    {
      while(ss_rep >= Self::s_dihedral_coefficients.size())
	Self::s_dihedral_coefficients.push_back(std::vector<FT>(4, 0));
      Self::s_dihedral_coefficients[ss_rep][num_coeff] = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_Lennard_Jones_attractive_constant(const std::string& p1, const std::string& p2, const FT& v)
    {
      typename Binary_parameters_map::iterator find1 = Self::s_Lennard_Jones_attractive_constants.find(p1);

      if(find1 == Self::s_Lennard_Jones_attractive_constants.end())
	find1 = Self::s_Lennard_Jones_attractive_constants.insert(std::make_pair(p1, Unary_parameters_map())).first;

      find1->second[p2] = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_Lennard_Jones_repulsive_constant(const std::string& p1, const std::string& p2, const FT& v)
    {
      typename Binary_parameters_map::iterator find1 = Self::s_Lennard_Jones_repulsive_constants.find(p1);

      if(find1 == Self::s_Lennard_Jones_repulsive_constants.end())
	find1 = Self::s_Lennard_Jones_repulsive_constants.insert(std::make_pair(p1, Unary_parameters_map())).first;

      find1->second[p2] = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_Lennard_Jones_epsilon_constant(unsigned index, const FT& v)
    {
      Self::s_Lennard_Jones_epsilon_constants[index] = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_Lennard_Jones_sigma_constant(unsigned index, const FT& v)
    {
      Self::s_Lennard_Jones_sigma_constants[index] = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_fudge_LJ_constant(const FT& v)
    {
      Self::s_fudge_LJ_constant = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_electrostatic_charge(unsigned index, const FT& v)
    {
      Self::s_electrostatic_charges[index] = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_fudge_QQ_constant(const FT& v)
    {
      Self::s_fudge_QQ_constant = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::parse_force_field(unsigned verbose, std::ostream& out)
    {
      //Prepare the DAG of names with the root wild card
      Self::s_dag.increment_maximal_height(3);
      Self::s_dag.add_vertex("*", 2);
      
      xmlDoc *doc = NULL;
      xmlNode *root_element = NULL;

      /*
       * this initialize the library and check potential ABI mismatches
       * between the version it was compiled for and the actual shared
       * library used.
       */
      LIBXML_TEST_VERSION

	/*parse the file and get the DOM */
	doc = xmlReadFile(Self::s_file_name.c_str(), NULL, 0);

      if (doc == NULL) {
        printf("error: could not parse file %s\n", Self::s_file_name.c_str());
      }

      /*Get the root element node */
      root_element = xmlDocGetRootElement(doc);

      if(root_element->type == XML_ELEMENT_NODE)
	{
	  std::string name((const char*)root_element->name);
	  if(name.compare("ForceField") == 0)
	    Self::parse_force_field_parameter_type(root_element->children, verbose, out);
	}
    
      
      /*free the document */
      xmlFreeDoc(doc);

      /*
       *Free the global variables that may
       *have been allocated by the parser.
       */
      xmlCleanupParser();
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::parse_force_field_parameter_type(xmlNode* a_node, unsigned verbose, std::ostream& out)
    {
      xmlNode *cur_node = NULL;

      for (cur_node = a_node; cur_node; cur_node = cur_node->next)
	{
	  if (cur_node->type == XML_ELEMENT_NODE)
	    {
	      std::string name((const char*)cur_node->name);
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
	      else if(name.compare("HarmonicAngleForce") == 0)
		Self::parse_force_field_harmonic_angle_force(cur_node);
	      else if(name.compare("PeriodicTorsionForce") == 0)
		Self::parse_force_field_periodic_torsion_force(cur_node);
	      else if(name.compare("NonbondedForce") == 0)
		Self::parse_force_field_non_bonded_force(cur_node);
	    }

	}
      
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    std::string
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_value(xmlNode* node, const std::string& key)
    {
      xmlChar* val = xmlGetProp(node, (const xmlChar*)key.c_str());
      return std::string((const char*)val);
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    std::string
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_value(xmlNode* node, const std::string& key, std::string)
    {
      return Self::get_value(node, key);
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    int
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_value(xmlNode* node, const std::string& key, int)
    {
      return atoi(Self::get_value(node, key).c_str());
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    FT
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_value(xmlNode* node, const std::string& key, FT)
    {
      return atof(Self::get_value(node, key).c_str());
    }
    
    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::parse_force_field_atom_types(xmlNode* a_node)
    {
      typename Wildcards_DAG::Vertex wildcard = *Self::s_dag.layer_begin(2);

      xmlNode *cur_node = NULL;
      for (cur_node = a_node->children; cur_node; cur_node = cur_node->next)
	{
	  if (cur_node->type == XML_ELEMENT_NODE)
	    {
	      std::string node_name((const char*)cur_node->name);
	      if(node_name.compare("Type") == 0)
		{
		  int index = Self::get_value(cur_node, "name", int());
		  std::string name = Self::get_value(cur_node, "class", std::string());
		  std::string element = Self::get_value(cur_node, "element", std::string());
		  FT mass = Self::get_value(cur_node, "mass", FT());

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

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::parse_force_field_residues(xmlNode* a_node)
    {
      xmlNode *cur_node = NULL;
      for (cur_node = a_node->children; cur_node; cur_node = cur_node->next)
	{
	  if (cur_node->type == XML_ELEMENT_NODE)
	    {
	      std::string node_name((const char*)cur_node->name);
	      if(node_name.compare("Residue") == 0)
		{
		  std::string res_name = Self::get_value(cur_node, "name");
		  Self::parse_force_field_residue(res_name, cur_node);
		}
	    }

	}
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::parse_force_field_ss_types(xmlNode* a_node)
    {
      xmlNode *cur_node = NULL;
      for (cur_node = a_node->children; cur_node; cur_node = cur_node->next)
	{
	  if (cur_node->type == XML_ELEMENT_NODE)
	    {
	      std::string node_name((const char*)cur_node->name);
	      if(node_name.compare("Type") == 0)
		{
		  int index = Self::get_value(cur_node, "name", 0);
		  std::string name = Self::get_value(cur_node, "class");
		  FT a = Self::get_value(cur_node, "coeff1", FT());
		  FT b = Self::get_value(cur_node, "coeff2", FT());
		  FT c = Self::get_value(cur_node, "coeff3", FT());
		  FT d = Self::get_value(cur_node, "coeff4", FT());
		  Self::set_dihedral_coefficient(index, 0, a);
		  Self::set_dihedral_coefficient(index, 1, b);
		  Self::set_dihedral_coefficient(index, 2, c);
		  Self::set_dihedral_coefficient(index, 3, d);
		}
	    }

	}
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::parse_force_field_ss(xmlNode* a_node)
    {
      xmlNode *cur_node = NULL;
      for (cur_node = a_node->children; cur_node; cur_node = cur_node->next)
	{
	  if (cur_node->type == XML_ELEMENT_NODE)
	    {
	      std::string node_name((const char*)cur_node->name);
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

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::parse_force_field_residue(const std::string& res_name, xmlNode* a_node)
    {
      xmlNode *cur_node = NULL;
      for (cur_node = a_node->children; cur_node; cur_node = cur_node->next)
	{
	  if (cur_node->type == XML_ELEMENT_NODE)
	    {
	      std::string node_name((const char*)cur_node->name);
	      if(node_name.compare("Atom") == 0)
		{
		  std::string atom_name = Self::get_value(cur_node, "name");
		  int atom_index = Self::get_value(cur_node, "type", int());
		  Self::s_name_to_index.insert(std::make_pair(atom_name + "-" + res_name, atom_index));
		}
	    }

	}
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::parse_force_field_harmonic_bond_force(xmlNode* a_node)
    {
      xmlNode *cur_node = NULL;
      for (cur_node = a_node->children; cur_node; cur_node = cur_node->next)
	{
	  if (cur_node->type == XML_ELEMENT_NODE)
	    {
	      std::string node_name((const char*)cur_node->name);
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
		  
		  FT length = Self::get_value(cur_node, "length", FT());
		  FT k = Self::get_value(cur_node, "k", FT());

		  Self::set_equilibrium_bond_length(p1, p2, length);
		  Self::set_bond_length_force_constant(p1, p2, k);
		}
	    }

	}

    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::parse_force_field_harmonic_angle_force(xmlNode* a_node)
    {
      xmlNode *cur_node = NULL;
      for (cur_node = a_node->children; cur_node; cur_node = cur_node->next)
	{
	  if (cur_node->type == XML_ELEMENT_NODE)
	    {
	      std::string node_name((const char*)cur_node->name);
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

		  FT angle = Self::get_value(cur_node, "angle", FT());
		  if(Self::s_is_degree)
		    angle = angle/360.*2.*CGAL_PI;
		  FT k = Self::get_value(cur_node, "k", FT());
		  
		  Self::set_equilibrium_bond_angle(p1, p2, p3, angle);
		  Self::set_bond_angle_force_constant(p1, p2, p3, k);
		}
	    }
	}
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::parse_force_field_periodic_torsion_force(xmlNode* a_node)
    {
      xmlNode *cur_node = NULL;
      for (cur_node = a_node->children; cur_node; cur_node = cur_node->next)
	{
	  if (cur_node->type == XML_ELEMENT_NODE)
	    {
	      std::string node_name((const char*)cur_node->name);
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

		  // if(node_name.compare("Proper") == 0 && p4 < p1)
		  //   {
		  //     std::swap(p1, p4);
		  //     std::swap(p2, p3);
		  //   }
		  int n = 1;
		  std::ostringstream oss;
		  oss << "periodicity" << n;
		  xmlChar* val = xmlGetProp(cur_node, (const xmlChar*)oss.str().c_str());
		  do
		    {
		      std::ostringstream oss_periodicity;
		      oss_periodicity << "periodicity" << n;
		      int periodicity = Self::get_value(cur_node, oss_periodicity.str(), int());
		      
		      std::ostringstream oss_phase;
		      oss_phase << "phase" << n;
		      FT phase = Self::get_value(cur_node, oss_phase.str(), FT());
		      
		      std::ostringstream oss_k;
		      oss_k << "k" << n;
		      FT k = Self::get_value(cur_node, oss_k.str(), FT());
		  
		      if(Self::s_is_degree)
			phase = phase/360.*2.*CGAL_PI;
		      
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
		      val = xmlGetProp(cur_node, (const xmlChar*)oss2.str().c_str());
		    }
		  while(val != NULL);
		}
	    }
	}
    }


    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::parse_force_field_non_bonded_force(xmlNode* a_node)
    {
      FT coulomb = Self::get_value(a_node, "coulomb14scale", FT());
      FT lj = Self::get_value(a_node, "lj14scale", FT());
      Self::set_fudge_LJ_constant(lj);
      Self::set_fudge_QQ_constant(coulomb);

      xmlNode *cur_node = NULL;
      for (cur_node = a_node->children; cur_node; cur_node = cur_node->next)
	{
	  if (cur_node->type == XML_ELEMENT_NODE)
	    {
	      std::string node_name((const char*)cur_node->name);
	      if(node_name.compare("Atom") == 0)
		{
		  int index = Self::get_value(cur_node, "type", int());
		  FT charge = Self::get_value(cur_node, "charge", FT());
		  FT sigma = Self::get_value(cur_node, "sigma", FT());
		  FT epsilon = Self::get_value(cur_node, "epsilon", FT());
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
		  FT att = Self::get_value(cur_node, "attractive", FT());
		  FT rep = Self::get_value(cur_node, "repulsive", FT());
		  Self::set_Lennard_Jones_attractive_constant(p1, p2, att);
		  Self::set_Lennard_Jones_repulsive_constant(p1, p2, rep);
		}
	    }
	}
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    template <class UnaryMap>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::complete_missing_unary_parameters_values(UnaryMap& map, bool replace)
    {      
      std::vector<typename UnaryMap::iterator> wildcards;
      for(typename UnaryMap::iterator it = map.begin(); it != map.end(); it++)
	//We only expect names of the form *, ELEMENT* or ATOMNAME,
	//since these parameters are necessary independent from the
	//residue.
	if(it->first.find_first_of("*") != std::string::npos)
	  wildcards.push_back(it);

      std::cout << "wild cards found at first level : " << wildcards.size() << std::endl;
      for(unsigned i = 0; i < wildcards.size(); i++)
	{
	  std::vector<typename Wildcards_DAG::Vertex> vertices;
	  Self::s_dag.find_vertices_compared_to_data(wildcards[i]->first, std::back_inserter(vertices), Str_equal());
	  typename Wildcards_DAG::Vertex wildcard = vertices.front();
	  vertices.clear();
	  Self::s_dag.get_minimal_elements_from(wildcard, std::back_inserter(vertices));
	  for(unsigned j = 0; j < vertices.size(); j++)
	    {
	      typename UnaryMap::iterator find = map.find(Self::s_dag[vertices[j]]);
	      if(replace || find == map.end())
		map[Self::s_dag[vertices[j]]] = wildcards[i]->second;
	    }
	}
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    template <class BinaryMap>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::complete_missing_binary_parameters_values(BinaryMap& map, bool replace)
    {      
      std::vector<std::pair<typename BinaryMap::iterator, typename BinaryMap::mapped_type::iterator> > wildcards;
      for(typename BinaryMap::iterator it = map.begin(); it != map.end(); it++)
	for(typename BinaryMap::mapped_type::iterator jt = it->second.begin(); jt != it->second.end(); jt++)
	  //We only expect names of the form *, ELEMENT* or ATOMNAME-*,
	  //since these parameters are independent from the residue, and
	  //no full wild card is used.
	  if(jt->first.find_first_of("*") != std::string::npos)
	    wildcards.push_back(std::make_pair(it, jt));

      for(unsigned i = 0; i < wildcards.size(); i++)
	{
	  std::vector<typename Wildcards_DAG::Vertex> vertices;
	  Self::s_dag.find_vertices_compared_to_data(wildcards[i].second->first, std::back_inserter(vertices), Str_equal());
	  typename Wildcards_DAG::Vertex wildcard = vertices.front();
	  vertices.clear();
	  Self::s_dag.get_minimal_elements_from(wildcard, std::back_inserter(vertices));
	  for(unsigned j = 0; j < vertices.size(); j++)
	    {
	      typename BinaryMap::mapped_type::iterator find = wildcards[i].first->second.find(Self::s_dag[vertices[j]]);
	      if(replace || find == wildcards[i].first->second.end())
		wildcards[i].first->second[Self::s_dag[vertices[j]]] = wildcards[i].second->second;
	    }
	}
      
      Self::complete_missing_unary_parameters_values(map, false);
    }
    
    template <class CovalentStructure, class GetParticleName, class FT>
    template <class TernaryMap>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::complete_missing_ternary_parameters_values(TernaryMap& map, bool replace)
    {
      std::vector<std::pair<typename TernaryMap::mapped_type::iterator, typename TernaryMap::mapped_type::mapped_type::iterator> > wildcards;
      for(typename TernaryMap::iterator it = map.begin(); it != map.end(); it++)
	for(typename TernaryMap::mapped_type::iterator jt = it->second.begin(); jt != it->second.end(); jt++)
	  for(typename TernaryMap::mapped_type::mapped_type::iterator kt = jt->second.begin(); kt != jt->second.end(); kt++)
	    //We only expect names of the form *, ELEMENT* or ATOMNAME-*,
	    //since these parameters are independent from the residue, and
	    //no full wild card is used.
	    if(kt->first.find_first_of("*") != std::string::npos)
	      wildcards.push_back(std::make_pair(jt, kt));

      for(unsigned i = 0; i < wildcards.size(); i++)
	{
	  std::vector<typename Wildcards_DAG::Vertex> vertices;
	  Self::s_dag.find_vertices_compared_to_data(wildcards[i].second->first, std::back_inserter(vertices), Str_equal());
	  typename Wildcards_DAG::Vertex wildcard = vertices.front();
	  vertices.clear();
	  Self::s_dag.get_minimal_elements_from(wildcard, std::back_inserter(vertices));
	  for(unsigned j = 0; j < vertices.size(); j++)
	    {
	      typename TernaryMap::mapped_type::mapped_type::iterator find = wildcards[i].first->second.find(Self::s_dag[vertices[j]]);
	      if(replace || find == wildcards[i].first->second.end())
		wildcards[i].first->second[Self::s_dag[vertices[j]]] = wildcards[i].second->second;
	    }
	}
      
      Self::complete_missing_binary_parameters_values(map, false);
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    template <class QuinternaryMap>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::complete_missing_quinternary_parameters_values(QuinternaryMap& map, bool replace)
    {
      
      std::vector<std::pair<typename QuinternaryMap::mapped_type::mapped_type::iterator, typename QuinternaryMap::mapped_type::mapped_type::mapped_type::iterator> > wildcards;
      for(typename QuinternaryMap::iterator it = map.begin(); it != map.end(); it++)
	for(typename QuinternaryMap::mapped_type::iterator jt = it->second.begin(); jt != it->second.end(); jt++)
	  for(typename QuinternaryMap::mapped_type::mapped_type::iterator kt = jt->second.begin(); kt != jt->second.end(); kt++)
	    for(typename QuinternaryMap::mapped_type::mapped_type::mapped_type::iterator lt = kt->second.begin(); lt != kt->second.end(); lt++)
	      //We only expect names of the form *, ELEMENT* or
	      //ATOMNAME-*, since these parameters are independent
	      //from the residue, and no full wild card is used.
	      {		
		if(lt->first.find_first_of("*") != std::string::npos)
		  wildcards.push_back(std::make_pair(kt, lt));
	      }

      std::cout << "wild cards found at fourth level : " << wildcards.size() << std::endl;
      
      for(unsigned i = 0; i < wildcards.size(); i++)
	{
	  std::vector<typename Wildcards_DAG::Vertex> vertices;
	  Self::s_dag.find_vertices_compared_to_data(wildcards[i].second->first, std::back_inserter(vertices), Str_equal());
	  typename Wildcards_DAG::Vertex wildcard = vertices.front();
	  vertices.clear();
	  Self::s_dag.get_minimal_elements_from(wildcard, std::back_inserter(vertices));
	  for(unsigned j = 0; j < vertices.size(); j++)
	    {
	      typename QuinternaryMap::mapped_type::mapped_type::mapped_type::iterator find = wildcards[i].first->second.find(Self::s_dag[vertices[j]]);
	      if(replace || find == wildcards[i].first->second.end())
		wildcards[i].first->second[Self::s_dag[vertices[j]]] = wildcards[i].second->second;
	    }
	}
      
      Self::complete_missing_ternary_parameters_values(map, false);
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    template <class UnaryMap>
    FT
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::find_parameter(const Covalent_structure& C, const Particle_rep& p, UnaryMap& map)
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

    template <class CovalentStructure, class GetParticleName, class FT>
    template <class BinaryMap>
    FT
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::find_parameter(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, BinaryMap& map)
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
      
      std::vector<FT> params;
      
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

    template <class CovalentStructure, class GetParticleName, class FT>
    template <class TernaryMap>
    FT
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::find_parameter(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, TernaryMap& map)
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
      
      std::vector<FT> params;
      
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

    template <class CovalentStructure, class GetParticleName, class FT>
    template <class QuinternaryMap>
    const typename QuinternaryMap::mapped_type::mapped_type::mapped_type::mapped_type*
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::find_parameter(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t, QuinternaryMap& map)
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

      assert(params.size() <= 1);
      if(params.empty())
	return NULL;
      else
	return params[0];
    }

    
    template <class CovalentStructure, class GetParticleName, class FT>
    bool
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::load(unsigned verbose, std::ostream& out)
    {

      if(verbose > 0)
	out << "Force Field Parameters Loader statistics :" << std::endl;
      Self::parse_force_field(verbose, out);

      //When non specified values exist, complete the maps with
      //missing specified values.
      // if(verbose > 0)
      // 	out << "-- Completing missing bond parameters..." << std::endl;
      // Self::complete_missing_binary_parameters_values(Self::s_equilibrium_bond_length, false);
      // Self::complete_missing_binary_parameters_values(Self::s_bond_length_force_constant, false);
      // if(verbose > 0)
      // 	out << "-- Completing missing bond angles parameters..." << std::endl;
      // Self::complete_missing_ternary_parameters_values(Self:: s_equilibrium_bond_angle, false);
      // Self::complete_missing_ternary_parameters_values(Self::s_bond_angle_force_constant, false);
      // if(verbose > 0)
      // 	out << "-- Completing missing torsion angles parameters..." << std::endl;
      // Self::complete_missing_quinternary_parameters_values(Self::s_equilibrium_torsion_angle, false);
      // Self::complete_missing_quinternary_parameters_values(Self::s_torsion_angle_force_constant, false); 
      
      
      // if(verbose > 0)
      // 	out << "-- Completing missing improper angles parameters..." << std::endl;
      // Self::complete_missing_quinternary_parameters_values(Self::s_equilibrium_improper_angle, false);
      // Self::complete_missing_quinternary_parameters_values(Self::s_improper_angle_force_constant, false);
      
      // if(verbose > 0)
      // 	out << "-- Completing missing non-bonded parameters..." << std::endl;
      // Self::complete_missing_binary_parameters_values(Self::s_Lennard_Jones_attractive_constants, false);
      // Self::complete_missing_binary_parameters_values(Self::s_Lennard_Jones_repulsive_constants, false);
            
      return true;
    }
      

    template <class CovalentStructure, class GetParticleName, class FT>
    bool
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::check_options(std::string& message)const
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

    template <class CovalentStructure, class GetParticleName, class FT>
    std::string
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::get_output_prefix(void)const
    {
      boost::filesystem::path path(Self::s_file_name);
      std::ostringstream prefix_oss;
      prefix_oss << "_parameters_filename_"  << path.stem().string() << "_";
      return prefix_oss.str();
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    std::string
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::get_name(void)const
    {
      return "SBL::IO::T_Potential_energy_parameters";
    }
    
    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    set_file_name(const std::string& file_name)
    {
      Self::s_file_name = file_name;
    }
    
    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    set_metric_scale_factor(const FT& factor)
    {
      Self::s_metric_scale_factor = factor;
    }
    
    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    set_is_degree(bool is_degree)
    {
      Self::s_is_degree = is_degree;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    const FT&
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_metric_scale_factor(void)
    {
      return Self::s_metric_scale_factor;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    FT
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_equilibrium_bond_length(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q)
    {
      return Self::find_parameter(C, p, q, Self::s_equilibrium_bond_length);
      // std::string name_p = GetParticleName()(C, p);
      // if(Self::s_name_to_index.find(name_p) == Self::s_name_to_index.end())
      // 	return 0;
      // unsigned i = Self::s_name_to_index[name_p];
      // std::string tp = Self::s_index_to_type[i];
      // std::string name_q = GetParticleName()(C, q);
      // if(Self::s_name_to_index.find(name_q) == Self::s_name_to_index.end())
      // 	return 0;
      // unsigned j = Self::s_name_to_index[name_q];
      // std::string tq = Self::s_index_to_type[j];

      // if(tq < tp)
      // 	std::swap(tp, tq);
      
      // typename Binary_parameters_map::iterator find_p = Self::s_equilibrium_bond_length.find(tp);
      // if(find_p == Self::s_equilibrium_bond_length.end())
      // 	return 0;

      // typename Unary_parameters_map::iterator find_q = find_p->second.find(tq);      
      // if(find_q == find_p->second.end())
      // 	return 0;

      // return find_q->second;
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    FT
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_bond_length_force_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q)
    {
      return Self::find_parameter(C, p, q, Self::s_bond_length_force_constant);
      // std::string name_p = GetParticleName()(C, p);
      // if(Self::s_name_to_index.find(name_p) == Self::s_name_to_index.end())
      // 	return 0;
      // unsigned i = Self::s_name_to_index[name_p];
      // std::string tp = Self::s_index_to_type[i];
      // std::string name_q = GetParticleName()(C, q);
      // if(Self::s_name_to_index.find(name_q) == Self::s_name_to_index.end())
      // 	return 0;
      // unsigned j = Self::s_name_to_index[name_q];
      // std::string tq = Self::s_index_to_type[j];

      // if(tq < tp)
      // 	std::swap(tp, tq);
            
      // typename Binary_parameters_map::iterator find_p = Self::s_bond_length_force_constant.find(tp);
      // if(find_p == Self::s_bond_length_force_constant.end())
      // 	return 0;

      // typename Unary_parameters_map::iterator find_q = find_p->second.find(tq);      
      // if(find_q == find_p->second.end())
      // 	return 0;
      
      // return find_q->second;
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    FT
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_equilibrium_bond_angle(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r)
    {
      return Self::find_parameter(C, p, q, r, Self::s_equilibrium_bond_angle);
      // std::string name_p = GetParticleName()(C, p);
      // if(Self::s_name_to_index.find(name_p) == Self::s_name_to_index.end())
      // 	return 0;
      // unsigned i = Self::s_name_to_index[name_p];
      // std::string tp = Self::s_index_to_type[i];
      // std::string name_q = GetParticleName()(C, q);
      // if(Self::s_name_to_index.find(name_q) == Self::s_name_to_index.end())
      // 	return 0;
      // unsigned j = Self::s_name_to_index[name_q];
      // std::string tq = Self::s_index_to_type[j];
      // std::string name_r = GetParticleName()(C, r);
      // if(Self::s_name_to_index.find(name_r) == Self::s_name_to_index.end())
      // 	return 0;
      // unsigned k = Self::s_name_to_index[name_r];
      // std::string tr = Self::s_index_to_type[k];

      // if(tr < tp)
      // 	std::swap(tp, tr);
      
      // typename Ternary_parameters_map::iterator find_p = Self::s_equilibrium_bond_angle.find(tp);
      // if(find_p == Self::s_equilibrium_bond_angle.end())
      // 	return 0;

      // typename Binary_parameters_map::iterator find_q = find_p->second.find(tq);      
      // if(find_q == find_p->second.end())
      // 	return 0;

      // typename Unary_parameters_map::iterator find_r = find_q->second.find(tr);      
      // if(find_r == find_q->second.end())
      // 	return 0;
      
      // return find_r->second;
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    FT
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_bond_angle_force_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r)
    {
      return Self::find_parameter(C, p, q, r, Self::s_bond_angle_force_constant);
      // std::string name_p = GetParticleName()(C, p);
      // if(Self::s_name_to_index.find(name_p) == Self::s_name_to_index.end())
      // 	return 0;
      // unsigned i = Self::s_name_to_index[name_p];
      // std::string tp = Self::s_index_to_type[i];
      // std::string name_q = GetParticleName()(C, q);
      // if(Self::s_name_to_index.find(name_q) == Self::s_name_to_index.end())
      // 	return 0;
      // unsigned j = Self::s_name_to_index[name_q];
      // std::string tq = Self::s_index_to_type[j];
      // std::string name_r = GetParticleName()(C, r);
      // if(Self::s_name_to_index.find(name_r) == Self::s_name_to_index.end())
      // 	return 0;
      // unsigned k = Self::s_name_to_index[name_r];
      // std::string tr = Self::s_index_to_type[k];

      // if(tr < tp)
      // 	std::swap(tp, tr);
      
      // typename Ternary_parameters_map::iterator find_p = Self::s_bond_angle_force_constant.find(tp);
      // if(find_p == Self::s_bond_angle_force_constant.end())
      // 	return 0;

      // typename Binary_parameters_map::iterator find_q = find_p->second.find(tq);      
      // if(find_q == find_p->second.end())
      // 	return 0;

      // typename Unary_parameters_map::iterator find_r = find_q->second.find(tr);      
      // if(find_r == find_q->second.end())
      // 	return 0;
      
      // return find_r->second;
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    const std::map<unsigned, FT>*
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_equilibrium_torsion_angles(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t)
    {
      return Self::find_parameter(C, p, q, r, t, Self::s_equilibrium_torsion_angle);

      // std::string name_p = GetParticleName()(C, p);
      // if(Self::s_name_to_index.find(name_p) == Self::s_name_to_index.end())
      // 	return 0;
      // unsigned i = Self::s_name_to_index[name_p];
      // std::string tp = Self::s_index_to_type[i];
      // std::string name_q = GetParticleName()(C, q);
      // if(Self::s_name_to_index.find(name_q) == Self::s_name_to_index.end())
      // 	return 0;
      // unsigned j = Self::s_name_to_index[name_q];
      // std::string tq = Self::s_index_to_type[j];
      // std::string name_r = GetParticleName()(C, r);
      // if(Self::s_name_to_index.find(name_r) == Self::s_name_to_index.end())
      // 	return 0;
      // unsigned k = Self::s_name_to_index[name_r];
      // std::string tr = Self::s_index_to_type[k];
      // std::string name_t = GetParticleName()(C, t);
      // if(Self::s_name_to_index.find(name_t) == Self::s_name_to_index.end())
      // 	return 0;
      // unsigned l = Self::s_name_to_index[name_t];
      // std::string tt = Self::s_index_to_type[l];

      // if(tt < tp)
      //  	{
      //  	  std::swap(tp, tt);
      //  	  std::swap(tq, tr);
      //  	}
      
      // typename Quinternary_torsion_parameters_map::iterator find_p = Self::s_equilibrium_torsion_angle.find(tp);
      // if(find_p == Self::s_equilibrium_torsion_angle.end())
      // 	return NULL;
      // typename Quaternary_torsion_parameters_map::iterator find_q = find_p->second.find(tq);
      // if(find_q == find_p->second.end())
      // 	return NULL;
      // typename Ternary_torsion_parameters_map::iterator find_r = find_q->second.find(tr);
      // if(find_r == find_q->second.end())
      // 	return NULL;
      // typename Binary_torsion_parameters_map::iterator find_t = find_r->second.find(tt);
      // if(find_t == find_r->second.end())
      // 	return NULL;
      // return &find_t->second;
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    const std::map<unsigned, FT>*
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_torsion_angle_force_constants(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t)
    {
      return Self::find_parameter(C, p, q, r, t, Self::s_torsion_angle_force_constant);
      
      // std::string name_p = GetParticleName()(C, p);
      // if(Self::s_name_to_index.find(name_p) == Self::s_name_to_index.end())
      // 	return 0;
      // unsigned i = Self::s_name_to_index[name_p];
      // std::string tp = Self::s_index_to_type[i];
      // std::string name_q = GetParticleName()(C, q);
      // if(Self::s_name_to_index.find(name_q) == Self::s_name_to_index.end())
      // 	return 0;
      // unsigned j = Self::s_name_to_index[name_q];
      // std::string tq = Self::s_index_to_type[j];
      // std::string name_r = GetParticleName()(C, r);
      // if(Self::s_name_to_index.find(name_r) == Self::s_name_to_index.end())
      // 	return 0;
      // unsigned k = Self::s_name_to_index[name_r];
      // std::string tr = Self::s_index_to_type[k];
      // std::string name_t = GetParticleName()(C, t);
      // if(Self::s_name_to_index.find(name_t) == Self::s_name_to_index.end())
      // 	return 0;
      // unsigned l = Self::s_name_to_index[name_t];
      // std::string tt = Self::s_index_to_type[l];

      // // if(tt < tp)
      // // 	{
      // // 	  std::swap(tp, tt);
      // // 	  std::swap(tq, tr);
      // // 	}
      
      // const std::map<unsigned, FT>* ks = NULL;
	
      // typename Quinternary_torsion_parameters_map::iterator find_p = Self::s_torsion_angle_force_constant.find(tp);
      // if(find_p != Self::s_torsion_angle_force_constant.end())
      // 	{
      // 	  typename Quaternary_torsion_parameters_map::iterator find_q = find_p->second.find(tq);
      // 	  if(find_q != find_p->second.end())
      // 	    {
      // 	      typename Ternary_torsion_parameters_map::iterator find_r = find_q->second.find(tr);
      // 	      if(find_r != find_q->second.end())
      // 		{
      // 		  typename Binary_torsion_parameters_map::iterator find_t = find_r->second.find(tt);
      // 		  if(find_t != find_r->second.end())
      // 		    {
      // 		      ks = &find_t->second;
      // 		    }
      // 		}
      // 	    }
      // 	}	

      // return ks;
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    FT
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_equilibrium_improper_angle(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t)
    {
      const Unary_torsion_parameters_map* params = Self::find_parameter(C, p, q, r, t, Self::s_equilibrium_improper_angle);
      if(params == NULL)
	return 0;
      else
	return params->begin()->second;
      
      // std::string name_p = GetParticleName()(C, p);
      // if(Self::s_name_to_index.find(name_p) == Self::s_name_to_index.end())
      // 	return 0;
      // unsigned i = Self::s_name_to_index[name_p];
      // std::string tp = Self::s_index_to_type[i];
      // std::string name_q = GetParticleName()(C, q);
      // if(Self::s_name_to_index.find(name_q) == Self::s_name_to_index.end())
      // 	return 0;
      // unsigned j = Self::s_name_to_index[name_q];
      // std::string tq = Self::s_index_to_type[j];
      // std::string name_r = GetParticleName()(C, r);
      // if(Self::s_name_to_index.find(name_r) == Self::s_name_to_index.end())
      // 	return 0;
      // unsigned k = Self::s_name_to_index[name_r];
      // std::string tr = Self::s_index_to_type[k];
      // std::string name_t = GetParticleName()(C, t);
      // if(Self::s_name_to_index.find(name_t) == Self::s_name_to_index.end())
      // 	return 0;
      // unsigned l = Self::s_name_to_index[name_t];
      // std::string tt = Self::s_index_to_type[l];

      // typename Quinternary_torsion_parameters_map::iterator find_p = Self::s_equilibrium_improper_angle.find(tp);
      // if(find_p == Self::s_equilibrium_improper_angle.end())
      // 	return 0;
      // typename Quaternary_torsion_parameters_map::iterator find_q = find_p->second.find(tq);
      // if(find_q == find_p->second.end())
      // 	return 0;
      // typename Ternary_torsion_parameters_map::iterator find_r = find_q->second.find(tr);
      // if(find_r == find_q->second.end())
      // 	return 0;
      // typename Binary_torsion_parameters_map::iterator find_t = find_r->second.find(tt);
      // if(find_t == find_r->second.end())
      // 	return 0;
      // return find_t->second.begin()->second;
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    FT
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_improper_angle_force_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t)
    {
      const Unary_torsion_parameters_map* params = Self::find_parameter(C, p, q, r, t, s_improper_angle_force_constant);
      if(params == NULL)
	return 0;
      else
	return params->begin()->second;
      
      // std::string name_p = GetParticleName()(C, p);
      // if(Self::s_name_to_index.find(name_p) == Self::s_name_to_index.end())
      // 	return 0;
      // unsigned i = Self::s_name_to_index[name_p];
      // std::string tp = Self::s_index_to_type[i];
      // std::string name_q = GetParticleName()(C, q);
      // if(Self::s_name_to_index.find(name_q) == Self::s_name_to_index.end())
      // 	return 0;
      // unsigned j = Self::s_name_to_index[name_q];
      // std::string tq = Self::s_index_to_type[j];
      // std::string name_r = GetParticleName()(C, r);
      // if(Self::s_name_to_index.find(name_r) == Self::s_name_to_index.end())
      // 	return 0;
      // unsigned k = Self::s_name_to_index[name_r];
      // std::string tr = Self::s_index_to_type[k];
      // std::string name_t = GetParticleName()(C, t);
      // if(Self::s_name_to_index.find(name_t) == Self::s_name_to_index.end())
      // 	return 0;
      // unsigned l = Self::s_name_to_index[name_t];
      // std::string tt = Self::s_index_to_type[l];
            
      // typename Quinternary_torsion_parameters_map::iterator find_p = Self::s_improper_angle_force_constant.find(tp);
      // if(find_p == Self::s_improper_angle_force_constant.end())
      // 	return 0;
      // typename Quaternary_torsion_parameters_map::iterator find_q = find_p->second.find(tq);
      // if(find_q == find_p->second.end())
      // 	return 0;
      // typename Ternary_torsion_parameters_map::iterator find_r = find_q->second.find(tr);
      // if(find_r == find_q->second.end())
      // 	return 0;
      // typename Binary_torsion_parameters_map::iterator find_t = find_r->second.find(tt);
      // if(find_t == find_r->second.end())
      // 	return 0;
      // return find_t->second.begin()->second;
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    FT
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_dihedral_coefficient(const Covalent_structure& C, const Particle_rep& p, unsigned i)
    {
      assert(i < 4);
      return Self::s_dihedral_coefficients[Self::s_secondary_structure[p] ][i];
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    FT
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_Lennard_Jones_attractive_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q)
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

      if(tq < tp)
	std::swap(tp, tq);

      
      if(Self::s_Lennard_Jones_sigma_constants.find(i) != Self::s_Lennard_Jones_sigma_constants.end() &&
	 Self::s_Lennard_Jones_sigma_constants[i] > 0 &&
	 Self::s_Lennard_Jones_sigma_constants.find(j) != Self::s_Lennard_Jones_sigma_constants.end() &&
	 Self::s_Lennard_Jones_sigma_constants[j] > 0)
	{
	  //The attractive term is set to -4*sigma^6
	  FT v = (Self::s_Lennard_Jones_sigma_constants[i] + Self::s_Lennard_Jones_sigma_constants[j])/2;
	  v *= v;
	  v = v*v*v;
	  return -4*v;
	}
      
      typename Binary_parameters_map::iterator find_p = Self::s_Lennard_Jones_attractive_constants.find(tp);
      if(find_p == Self::s_Lennard_Jones_attractive_constants.end())
	return 0;

      typename Unary_parameters_map::iterator find_q = find_p->second.find(tq);      
      if(find_q == find_p->second.end())
	return 0;

      return find_q->second;
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    FT
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_Lennard_Jones_repulsive_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q)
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

      if(tq < tp)
	std::swap(tp, tq);

      if(Self::s_Lennard_Jones_sigma_constants.find(i) != Self::s_Lennard_Jones_sigma_constants.end() &&
	 Self::s_Lennard_Jones_sigma_constants[i] > 0 &&
	 Self::s_Lennard_Jones_sigma_constants.find(j) != Self::s_Lennard_Jones_sigma_constants.end() &&
	 Self::s_Lennard_Jones_sigma_constants[j] > 0)
	{
	  //The repulsive term is set to 4*sigma^12
	  FT v = (Self::s_Lennard_Jones_sigma_constants[i] + Self::s_Lennard_Jones_sigma_constants[j])/2;
	  v *= v;
	  v = v*v*v;
	  return 4*v*v;
	}

      typename Binary_parameters_map::iterator find_p = Self::s_Lennard_Jones_repulsive_constants.find(tp);
      if(find_p == Self::s_Lennard_Jones_repulsive_constants.end())
	return 0;

      typename Unary_parameters_map::iterator find_q = find_p->second.find(tq);      
      if(find_q == find_p->second.end())
	return 0;
      
      return find_q->second;
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    FT
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_Lennard_Jones_epsilon_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q)
    {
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
	  return CGAL::sqrt(Self::s_Lennard_Jones_epsilon_constants[i1]*Self::s_Lennard_Jones_epsilon_constants[i2]);
	}
      else
	{
	  return Self::s_fudge_LJ_constant;
	}
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    FT
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_electrostatic_charge(const Covalent_structure& C, const Particle_rep& p)
    {
      std::string name_p = GetParticleName()(C, p);
      if(Self::s_name_to_index.find(name_p) == Self::s_name_to_index.end())
	return 0;
      unsigned index = Self::s_name_to_index[name_p];
      return Self::s_electrostatic_charges[index];
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    FT
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_electrostatic_epsilon_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q)
    {
      return Self::s_fudge_QQ_constant;
    }

  }//end namespace IO

}//end namespace SBL

#endif
