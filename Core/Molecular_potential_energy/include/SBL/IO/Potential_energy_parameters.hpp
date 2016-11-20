#ifndef _SBL_IO_POTENTIAL_ENERGY_PARAMETERS_HPP_
#define _SBL_IO_POTENTIAL_ENERGY_PARAMETERS_HPP_


#ifndef _SBL_MODULE_LOADER_BASE_HPP_
#include <SBL/IO/Loader_base.hpp>
#endif

#ifndef _BOOST_REGEX_HPP_
#define _BOOST_REGEX_HPP_
#include <boost/regex.hpp>
#endif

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

      typedef CovalentStructure                                        Covalent_structure;

      typedef typename CovalentStructure::Particle_rep                 Particle_rep;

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

      //! Number of different residues
      static unsigned s_nb_residue_types;
      
      //! Number of secondary structure element tyeps
      static unsigned s_nb_sse_types;
      
      //! Molecule types : mapping between their name and their
      //! representation here for accessing the parameters.
      static std::map<std::string, unsigned> s_molecule_types;
      
      //! Secondary structure associated to the input molecule, if any
      //! : the integer corresponds to the secondary structure type
      //! index in corresponding arrays
      static std::vector<unsigned> s_secondary_structure;
      
      //! For bond length potential energy calculations
      static std::vector<std::vector<FT> > s_equilibrium_bond_length;
      
      //! name rk_r/2 in Wales code
      static std::vector<std::vector<FT> > s_bond_length_force_constant;
      
      //! factor usually 1
      static std::vector<std::vector<FT> > s_bond_length_funct;
      
      //! For bond angle potential energy calculations
      static std::vector< std::vector<std::vector<FT> > > s_equilibrium_bond_angle;
      //! name rk_theta/2 in Wales code
      static std::vector< std::vector<std::vector<FT> > > s_bond_angle_force_constant;
      
      //! factor usually 1
      static std::vector< std::vector<std::vector<FT> > > s_bond_angle_funct;

      //! For torsion angle potential energy calculations
      static std::vector< std::vector<std::vector<std::vector<FT> > > > s_equilibrium_torsion_angle;
      
      //! For torsion angle potential energy calculations
      static std::vector< std::vector<std::vector<std::vector<FT> > > > s_torsion_angle_force_constant;
      //! factor usually 1
      static std::vector< std::vector<std::vector<std::vector<FT> > > > s_torsion_angle_funct;
      
      static std::vector< std::vector<std::vector<std::vector<int> > > >s_torsion_barrier_periodicity;
      
      //! Defines the four coefficients for each secondary structure element.
      static std::vector<std::vector<FT> > s_dihedral_coefficients;
            
      //! For attractive vdW potential energy calculations
      static std::vector<std::vector<FT> > s_Lennard_Jones_attractive_constants;
      
      //! For repulsive vdW potential energy calculations
      static std::vector<std::vector<FT> > s_Lennard_Jones_repulsive_constants;
      
      //! fudge Lennard Jones constant
      static FT s_fudge_LJ_constant;
      
      //! electrostatic charges (default is 0 for all)
      static std::vector<FT> s_electrostatic_charges;
      
      //! fudge screening factor constant
      static FT s_fudge_QQ_constant;
      
      static inline void set_equilibrium_bond_length(unsigned i, unsigned j, const FT& v);
      
      static inline void set_bond_length_force_constant(unsigned i, unsigned j, const FT& v);
      
      static inline void set_bond_length_funct(unsigned i, unsigned j, const FT& v);
      
      static inline void set_equilibrium_bond_angle(unsigned i, unsigned j, unsigned k, const FT& v);
      
      static inline void set_bond_angle_force_constant(unsigned i, unsigned j, unsigned k, const FT& v);
      
      static inline void set_bond_angle_funct(unsigned i, unsigned j, unsigned k, const FT& v);
      
      static inline void set_equilibrium_torsion_angle(unsigned i, unsigned j, unsigned k, unsigned l, const FT& v);
      
      static inline void set_torsion_angle_force_constant(unsigned i, unsigned j, unsigned k, unsigned l, const FT& v);
      
      static inline void set_torsion_barrier_periodicity(unsigned i, unsigned j, unsigned k, unsigned l, int pn);
      
      static inline void set_torsion_angle_funct(unsigned i, unsigned j, unsigned k, unsigned l, const FT& v);
      
      static inline void set_dihedral_coefficient(unsigned i, unsigned j, const FT& v);
      
      static inline void set_Lennard_Jones_attractive_constant(unsigned i, unsigned j, const FT& v);

      static inline void set_Lennard_Jones_repulsive_constant(unsigned i, unsigned j, const FT& v);

      static inline void set_fudge_LJ_constant(const FT& v);

      static inline void set_electrostatic_charge(unsigned i, const FT& v);

      static inline void set_fudge_QQ_constant(const FT& v);

      //! @}
      //! \name Mandatory Requirements
      //! @{

    private:
      
      template <class InputIterator>
      inline void parse_parameters_of_type(const std::string& parameter_type, InputIterator begin, InputIterator end, std::map<std::string, unsigned>& secondary_structure_types);
      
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
      
      static inline void set_metric_scale_factor(const FT& factor);
      
      static inline void set_is_degree(bool is_degree);
      
      //! @}
      //! \name Accessors
      //! @{
      
    public:
      
      //Metric scale factor to apply to metric terms in energy functions.
      static inline const FT& get_metric_scale_factor(void);
      
      //For bond length potential energy calculations
      static inline const FT& get_equilibrium_bond_length(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q);
      
      //name rk_r/2 in Wales code
      static inline const FT&  get_bond_length_force_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q);
      
      static inline const FT&  get_bond_length_funct(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q);
      
      //For bond angle potential energy calculations
      static inline const FT&  get_equilibrium_bond_angle(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r);
      
      //name rk_theta/2 in Wales code
      static inline const FT&  get_bond_angle_force_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r);
      
      static inline const FT&  get_bond_angle_funct(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r);
      
      //For torsion angle potential energy calculations
      static inline const FT&  get_equilibrium_torsion_angle(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t);
      
      //name rk_theta/2 in Wales code
      static inline const FT&  get_torsion_angle_force_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t);
      
      static inline int get_torsion_barrier_periodicity(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t);
      
      static inline const FT&  get_torsion_angle_funct(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t);

      //Defines the four coefficients for each secondary structure
      //element.
      static inline const FT&  get_dihedral_coefficient(const Covalent_structure& C, const Particle_rep& p, unsigned i);
      
      //For vdW potential energy calculations
      static inline const FT&  get_Lennard_Jones_attractive_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q);
      
      static inline const FT&  get_Lennard_Jones_repulsive_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q);  
      
      static inline const FT&  get_Lennard_Jones_epsilon_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q);  
      
      static inline const FT&  get_electrostatic_charge(const Covalent_structure& C, const Particle_rep& p);   
      
      static inline const FT&  get_electrostatic_epsilon_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q);      
      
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
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_nb_residue_types = 0; 
    
    template <class CovalentStructure, class GetParticleName, class FT>
    unsigned
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_nb_sse_types = 0;
        
    template <class CovalentStructure, class GetParticleName, class FT>
    std::map<std::string, unsigned>
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_molecule_types;
        
    template <class CovalentStructure, class GetParticleName, class FT>
    std::vector<unsigned>
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_secondary_structure;
                  
    template <class CovalentStructure, class GetParticleName, class FT>
    std::vector< std::vector< FT> >
      T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_equilibrium_bond_length;
    
    template <class CovalentStructure, class GetParticleName, class FT>
    std::vector< std::vector< FT> >
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_bond_length_force_constant;
    
    template <class CovalentStructure, class GetParticleName, class FT>
    std::vector< std::vector< FT> >
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_bond_length_funct;
      
    template <class CovalentStructure, class GetParticleName, class FT>
    std::vector< std::vector< std::vector< FT> > >
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_equilibrium_bond_angle;

    template <class CovalentStructure, class GetParticleName, class FT>
    std::vector< std::vector< std::vector< FT> > >
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_bond_angle_force_constant;

    template <class CovalentStructure, class GetParticleName, class FT>
    std::vector< std::vector< std::vector< FT> > >
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_bond_angle_funct;
    
    template <class CovalentStructure, class GetParticleName, class FT>
    std::vector< std::vector< std::vector< std::vector< FT> > > >
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_equilibrium_torsion_angle;

    template <class CovalentStructure, class GetParticleName, class FT>
    std::vector< std::vector< std::vector< std::vector< FT> > > >
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_torsion_angle_force_constant;
    
    template <class CovalentStructure, class GetParticleName, class FT>
    std::vector< std::vector< std::vector< std::vector< int> > > >
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_torsion_barrier_periodicity;
    
    template <class CovalentStructure, class GetParticleName, class FT>
    std::vector< std::vector< std::vector< std::vector< FT> > > >
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_torsion_angle_funct;
    
    template <class CovalentStructure, class GetParticleName, class FT>
    std::vector< std::vector< FT> >
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_dihedral_coefficients;

    template <class CovalentStructure, class GetParticleName, class FT>
    std::vector< std::vector< FT> >
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_Lennard_Jones_attractive_constants;
    
    template <class CovalentStructure, class GetParticleName, class FT>
    std::vector< std::vector< FT> >
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_Lennard_Jones_repulsive_constants;
    
    template <class CovalentStructure, class GetParticleName, class FT>
    FT
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_fudge_LJ_constant = 1;
      
    template <class CovalentStructure, class GetParticleName, class FT>
    std::vector<FT>
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_electrostatic_charges;
    
    template <class CovalentStructure, class GetParticleName, class FT>
    FT
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::s_fudge_QQ_constant = 1;
    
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
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_equilibrium_bond_length(unsigned i, unsigned j, const FT& v)
    {
      if(Self::s_equilibrium_bond_length.empty())
	Self::s_equilibrium_bond_length.resize(Self::s_nb_residue_types,
					       std::vector<FT>(Self::s_nb_residue_types, 0));

      Self::s_equilibrium_bond_length[i][j] = v;
      Self::s_equilibrium_bond_length[j][i] = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_bond_length_force_constant(unsigned i, unsigned j, const FT& v)
    {
      if(Self::s_bond_length_force_constant.empty())
	Self::s_bond_length_force_constant.resize(Self::s_nb_residue_types,
						  std::vector<FT>(Self::s_nb_residue_types, 0));

      
      Self::s_bond_length_force_constant[i][j] = v;
      Self::s_bond_length_force_constant[j][i] = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_bond_length_funct(unsigned i, unsigned j, const FT& v)
    {
      if(Self::s_bond_length_funct.empty())
	Self::s_bond_length_funct.resize(Self::s_nb_residue_types,
					 std::vector<FT>(Self::s_nb_residue_types, 0));

      Self::s_bond_length_funct[i][j] = v;
      Self::s_bond_length_funct[j][i] = v;

    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_equilibrium_bond_angle(unsigned i, unsigned j, unsigned k, const FT& v)
    {
      if(Self::s_equilibrium_bond_angle.empty())
	Self::s_equilibrium_bond_angle.resize(Self::s_nb_residue_types, std::vector< std::vector<FT> >(Self::s_nb_residue_types, std::vector<FT>(Self::s_nb_residue_types, 0)));
    
		  
      Self::s_equilibrium_bond_angle[i][j][k] = v;
      Self::s_equilibrium_bond_angle[i][k][j] = v;
      Self::s_equilibrium_bond_angle[j][i][k] = v;
      Self::s_equilibrium_bond_angle[j][k][i] = v;
      Self::s_equilibrium_bond_angle[k][i][j] = v;
      Self::s_equilibrium_bond_angle[k][j][i] = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_bond_angle_force_constant(unsigned i, unsigned j, unsigned k, const FT& v)
    {
      if( Self::s_bond_angle_force_constant.empty())
	Self::s_bond_angle_force_constant.resize(Self::s_nb_residue_types, std::vector< std::vector<FT> >(Self::s_nb_residue_types, std::vector<FT>(Self::s_nb_residue_types, 0)));
	      
      Self::s_bond_angle_force_constant[i][j][k] = v;	  
      Self::s_bond_angle_force_constant[i][k][j] = v;
      Self::s_bond_angle_force_constant[j][i][k] = v;
      Self::s_bond_angle_force_constant[j][k][i] = v;
      Self::s_bond_angle_force_constant[k][i][j] = v;
      Self::s_bond_angle_force_constant[k][j][i] = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_bond_angle_funct(unsigned i, unsigned j, unsigned k, const FT& v)
    {
      if(Self::s_bond_angle_funct.empty())
	Self::s_bond_angle_funct.resize(Self::s_nb_residue_types, std::vector< std::vector<FT> >(Self::s_nb_residue_types, std::vector<FT>(Self::s_nb_residue_types, 0)));
      
      Self::s_bond_angle_funct[i][j][k] = v;
      Self::s_bond_angle_funct[i][k][j] = v;
      Self::s_bond_angle_funct[j][i][k] = v;
      Self::s_bond_angle_funct[j][k][i] = v;
      Self::s_bond_angle_funct[k][i][j] = v;
      Self::s_bond_angle_funct[k][j][i] = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_equilibrium_torsion_angle(unsigned i, unsigned j, unsigned k, unsigned l, const FT& v)
    {
      if(Self::s_equilibrium_torsion_angle.empty())
	Self::s_equilibrium_torsion_angle.resize(Self::s_nb_residue_types, std::vector< std::vector<std::vector<FT> > >(Self::s_nb_residue_types, std::vector<std::vector<FT> >(Self::s_nb_residue_types, std::vector<FT>(Self::s_nb_residue_types, 0))));

      Self::s_equilibrium_torsion_angle[i][j][k][l] = v;
      Self::s_equilibrium_torsion_angle[i][j][l][k] = v;
      Self::s_equilibrium_torsion_angle[i][k][j][l] = v;
      Self::s_equilibrium_torsion_angle[i][k][l][j] = v;
      Self::s_equilibrium_torsion_angle[i][l][j][k] = v;
      Self::s_equilibrium_torsion_angle[i][l][k][j] = v;
      Self::s_equilibrium_torsion_angle[j][i][k][l] = v;
      Self::s_equilibrium_torsion_angle[j][i][l][k] = v;
      Self::s_equilibrium_torsion_angle[j][k][i][l] = v;
      Self::s_equilibrium_torsion_angle[j][k][l][i] = v;
      Self::s_equilibrium_torsion_angle[j][l][i][k] = v;
      Self::s_equilibrium_torsion_angle[j][l][k][i] = v;
      Self::s_equilibrium_torsion_angle[k][i][j][l] = v;
      Self::s_equilibrium_torsion_angle[k][i][l][j] = v;
      Self::s_equilibrium_torsion_angle[k][j][i][l] = v;
      Self::s_equilibrium_torsion_angle[k][j][l][i] = v;
      Self::s_equilibrium_torsion_angle[k][l][i][j] = v;
      Self::s_equilibrium_torsion_angle[k][l][j][i] = v;
      Self::s_equilibrium_torsion_angle[l][i][j][k] = v;
      Self::s_equilibrium_torsion_angle[l][i][k][j] = v;
      Self::s_equilibrium_torsion_angle[l][j][i][k] = v;
      Self::s_equilibrium_torsion_angle[l][j][k][i] = v;
      Self::s_equilibrium_torsion_angle[l][k][i][j] = v;
      Self::s_equilibrium_torsion_angle[l][k][j][i] = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_torsion_angle_force_constant(unsigned i, unsigned j, unsigned k, unsigned l, const FT& v)
    {
      if(Self::s_torsion_angle_force_constant.empty())
	Self::s_torsion_angle_force_constant.resize(Self::s_nb_residue_types, std::vector< std::vector<std::vector<FT> > >(Self::s_nb_residue_types, std::vector<std::vector<FT> >(Self::s_nb_residue_types, std::vector<FT>(Self::s_nb_residue_types, 0))));
      
      Self::s_torsion_angle_force_constant[i][j][k][l] = v;
      Self::s_torsion_angle_force_constant[i][j][l][k] = v;
      Self::s_torsion_angle_force_constant[i][k][j][l] = v;
      Self::s_torsion_angle_force_constant[i][k][l][j] = v;
      Self::s_torsion_angle_force_constant[i][l][j][k] = v;
      Self::s_torsion_angle_force_constant[i][l][k][j] = v;
      Self::s_torsion_angle_force_constant[j][i][k][l] = v;
      Self::s_torsion_angle_force_constant[j][i][l][k] = v;
      Self::s_torsion_angle_force_constant[j][k][i][l] = v;
      Self::s_torsion_angle_force_constant[j][k][l][i] = v;
      Self::s_torsion_angle_force_constant[j][l][i][k] = v;
      Self::s_torsion_angle_force_constant[j][l][k][i] = v;
      Self::s_torsion_angle_force_constant[k][i][j][l] = v;
      Self::s_torsion_angle_force_constant[k][i][l][j] = v;
      Self::s_torsion_angle_force_constant[k][j][i][l] = v;
      Self::s_torsion_angle_force_constant[k][j][l][i] = v;
      Self::s_torsion_angle_force_constant[k][l][i][j] = v;
      Self::s_torsion_angle_force_constant[k][l][j][i] = v;
      Self::s_torsion_angle_force_constant[l][i][j][k] = v;
      Self::s_torsion_angle_force_constant[l][i][k][j] = v;
      Self::s_torsion_angle_force_constant[l][j][i][k] = v;
      Self::s_torsion_angle_force_constant[l][j][k][i] = v;
      Self::s_torsion_angle_force_constant[l][k][i][j] = v;
      Self::s_torsion_angle_force_constant[l][k][j][i] = v;
    }


    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_torsion_barrier_periodicity(unsigned i, unsigned j, unsigned k, unsigned l, int pn)
    {
      if(Self::s_torsion_barrier_periodicity.empty())
	Self::s_torsion_barrier_periodicity.resize(Self::s_nb_residue_types, std::vector< std::vector<std::vector<int> > >(Self::s_nb_residue_types, std::vector<std::vector<int> >(Self::s_nb_residue_types, std::vector<int>(Self::s_nb_residue_types, 0))));
      
      Self::s_torsion_barrier_periodicity[i][j][k][l] = pn;
      Self::s_torsion_barrier_periodicity[i][j][l][k] = pn;
      Self::s_torsion_barrier_periodicity[i][k][j][l] = pn;
      Self::s_torsion_barrier_periodicity[i][k][l][j] = pn;
      Self::s_torsion_barrier_periodicity[i][l][j][k] = pn;
      Self::s_torsion_barrier_periodicity[i][l][k][j] = pn;
      Self::s_torsion_barrier_periodicity[j][i][k][l] = pn;
      Self::s_torsion_barrier_periodicity[j][i][l][k] = pn;
      Self::s_torsion_barrier_periodicity[j][k][i][l] = pn;
      Self::s_torsion_barrier_periodicity[j][k][l][i] = pn;
      Self::s_torsion_barrier_periodicity[j][l][i][k] = pn;
      Self::s_torsion_barrier_periodicity[j][l][k][i] = pn;
      Self::s_torsion_barrier_periodicity[k][i][j][l] = pn;
      Self::s_torsion_barrier_periodicity[k][i][l][j] = pn;
      Self::s_torsion_barrier_periodicity[k][j][i][l] = pn;
      Self::s_torsion_barrier_periodicity[k][j][l][i] = pn;
      Self::s_torsion_barrier_periodicity[k][l][i][j] = pn;
      Self::s_torsion_barrier_periodicity[k][l][j][i] = pn;
      Self::s_torsion_barrier_periodicity[l][i][j][k] = pn;
      Self::s_torsion_barrier_periodicity[l][i][k][j] = pn;
      Self::s_torsion_barrier_periodicity[l][j][i][k] = pn;
      Self::s_torsion_barrier_periodicity[l][j][k][i] = pn;
      Self::s_torsion_barrier_periodicity[l][k][i][j] = pn;
      Self::s_torsion_barrier_periodicity[l][k][j][i] = pn;
    }
    
    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_torsion_angle_funct(unsigned i, unsigned j, unsigned k, unsigned l, const FT& v)
    {
      if(Self::s_torsion_angle_funct.empty())
	Self::s_torsion_angle_funct.resize(Self::s_nb_residue_types, std::vector< std::vector<std::vector<FT> > >(Self::s_nb_residue_types, std::vector<std::vector<FT> >(Self::s_nb_residue_types, std::vector<FT>(Self::s_nb_residue_types, 0))));
      
      Self::s_torsion_angle_funct[i][j][k][l] = v;
      Self::s_torsion_angle_funct[i][j][l][k] = v;
      Self::s_torsion_angle_funct[i][k][j][l] = v;
      Self::s_torsion_angle_funct[i][k][l][j] = v;
      Self::s_torsion_angle_funct[i][l][j][k] = v;
      Self::s_torsion_angle_funct[i][l][k][j] = v;
      Self::s_torsion_angle_funct[j][i][k][l] = v;
      Self::s_torsion_angle_funct[j][i][l][k] = v;
      Self::s_torsion_angle_funct[j][k][i][l] = v;
      Self::s_torsion_angle_funct[j][k][l][i] = v;
      Self::s_torsion_angle_funct[j][l][i][k] = v;
      Self::s_torsion_angle_funct[j][l][k][i] = v;
      Self::s_torsion_angle_funct[k][i][j][l] = v;
      Self::s_torsion_angle_funct[k][i][l][j] = v;
      Self::s_torsion_angle_funct[k][j][i][l] = v;
      Self::s_torsion_angle_funct[k][j][l][i] = v;
      Self::s_torsion_angle_funct[k][l][i][j] = v;
      Self::s_torsion_angle_funct[k][l][j][i] = v;
      Self::s_torsion_angle_funct[l][i][j][k] = v;
      Self::s_torsion_angle_funct[l][i][k][j] = v;
      Self::s_torsion_angle_funct[l][j][i][k] = v;
      Self::s_torsion_angle_funct[l][j][k][i] = v;
      Self::s_torsion_angle_funct[l][k][i][j] = v;
      Self::s_torsion_angle_funct[l][k][j][i] = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_dihedral_coefficient(unsigned i, unsigned j, const FT& v)
    {
      if(Self::s_dihedral_coefficients.empty())
	Self::s_dihedral_coefficients.resize(Self::s_nb_sse_types, std::vector<FT>(4, 0));

      Self::s_dihedral_coefficients[i][j] = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_Lennard_Jones_attractive_constant(unsigned i, unsigned j, const FT& v)
    {
      if(Self::s_Lennard_Jones_attractive_constants.empty())
	Self::s_Lennard_Jones_attractive_constants.resize(Self::s_nb_residue_types,
							  std::vector<FT>(Self::s_nb_residue_types, 0));
      
      Self::s_Lennard_Jones_attractive_constants[i][j] = v;
      Self::s_Lennard_Jones_attractive_constants[j][i] = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_Lennard_Jones_repulsive_constant(unsigned i, unsigned j, const FT& v)
    {
      if(Self::s_Lennard_Jones_repulsive_constants.empty())
	Self::s_Lennard_Jones_repulsive_constants.resize(Self::s_nb_residue_types,
							 std::vector<FT>(Self::s_nb_residue_types, 0));
      
      Self::s_Lennard_Jones_repulsive_constants[i][j] = v;
      Self::s_Lennard_Jones_repulsive_constants[j][i] = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_fudge_LJ_constant(const FT& v)
    {
      Self::s_fudge_LJ_constant = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_electrostatic_charge(unsigned i, const FT& v)
    {
      if(Self::s_electrostatic_charges.empty())
	Self::s_electrostatic_charges.resize(Self::s_nb_residue_types, 0);
      
      Self::s_electrostatic_charges[i] = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::set_fudge_QQ_constant(const FT& v)
    {
      Self::s_fudge_QQ_constant = v;
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    template <class InputIterator>
    void
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::parse_parameters_of_type(const std::string& parameter_type, InputIterator begin, InputIterator end, std::map<std::string, unsigned>& secondary_structure_types)
    {
      for(InputIterator it = begin; it != end; it++)
	{
	  std::istringstream iss(*it);
	  if(parameter_type.compare("defaults") == 0)
	    {
	      int nbfunc, comb_rule;
	      std::string gen_pairs;
	      FT fudgeLJ, fudgeQQ;
	      iss >> nbfunc >> comb_rule >> gen_pairs >> fudgeLJ >> fudgeQQ;
	      Self::set_fudge_LJ_constant(fudgeLJ);
	      Self::set_fudge_QQ_constant(fudgeQQ);
	    }
	  else if(parameter_type.compare("moleculetype") == 0)
	    {
	      std::string name;
	      iss >> name;
	      Self::s_molecule_types.insert(std::make_pair(name, Self::s_nb_residue_types));
	      Self::s_nb_residue_types++;
	    }
	  else if(parameter_type.compare("atomtypes") == 0)
	    {
	      std::string name, ptype;
	      int atom_number;
	      FT mass, charge, sigma, epsilon;
	      iss >> name >> atom_number >> mass >> charge >> ptype >> sigma >> epsilon;
	      unsigned i = Self::s_molecule_types[name];
	      Self::set_electrostatic_charge(i, charge);		  
	    }
	  else if(parameter_type.compare("sstypes") == 0)
	    {
	      std::string name;
	      iss >> name;
	      secondary_structure_types.insert(std::make_pair(name, Self::s_nb_sse_types));
	      Self::s_nb_sse_types++;
	    }
	  else if(parameter_type.compare("secondary_structure") == 0)
	    {
	      std::string name;
	      iss >> name;
	      Self::s_secondary_structure.push_back(secondary_structure_types[name]);
	    }
	  else if(parameter_type.compare("bondtypes") == 0)
	    {		  
	      std::string p1, p2;
	      iss >> p1 >> p2;
	      unsigned i1 = Self::s_molecule_types[p1];
	      unsigned i2 = Self::s_molecule_types[p2];
	      FT d1; FT d2; FT d3;
	      iss >> d1 >> d2 >> d3;
	      Self::set_bond_length_funct(i1, i2, d1);
	      Self::set_equilibrium_bond_length(i1, i2, d2);
	      Self::set_bond_length_force_constant(i1, i2, d3);
	    }
	  else if(parameter_type.compare("angletypes") == 0)
	    {		  
	      std::string p1, p2, p3;
	      iss >> p1 >> p2 >> p3;
	      unsigned i1 = Self::s_molecule_types[p1];
	      unsigned i2 = Self::s_molecule_types[p2];
	      unsigned i3 = Self::s_molecule_types[p3];
	      FT d1, d2, d3;
	      iss >> d1 >> d2 >> d3;
	      if(Self::s_is_degree)
		d2 *= 2.*CGAL_PI/360.;
	      Self::set_bond_angle_funct(i1, i2, i3, d1);
	      Self::set_equilibrium_bond_angle(i1, i2, i3, d2);
	      Self::set_bond_angle_force_constant(i1, i2, i3, d3);
	    }
	  else if(parameter_type.compare("dihedraltypes") == 0)
	    {		  
	      std::string p1, p2, p3, p4;
	      iss >> p1 >> p2 >> p3 >> p4;
	      unsigned i1 = Self::s_molecule_types[p1];
	      unsigned i2 = Self::s_molecule_types[p2];
	      unsigned i3 = Self::s_molecule_types[p3];
	      unsigned i4 = Self::s_molecule_types[p4];
	      FT func, phase, kd;
	      int pn;
	      iss >> func >> phase >> kd >> pn;
	      if(Self::s_is_degree)
		phase *= 2.*CGAL_PI/360.;
	      Self::set_torsion_angle_funct(i1, i2, i3, i4, func);
	      Self::set_equilibrium_torsion_angle(i1, i2, i3, i4, phase);
	      Self::set_torsion_angle_force_constant(i1, i2, i3, i4, kd);
	      Self::set_torsion_barrier_periodicity(i1, i2, i3, i4, pn);
	    }
	  else if(parameter_type.compare("dihedrals_ss") == 0)
	    {		  
	      std::string p1;
	      iss >> p1;
	      unsigned i1 = secondary_structure_types[p1];
	      FT d1, d2, d3, d4;
	      iss >> d1 >> d2 >> d3 >> d4;
	      Self::set_dihedral_coefficient(i1, 0, d1);
	      Self::set_dihedral_coefficient(i1, 1, d2);
	      Self::set_dihedral_coefficient(i1, 2, d3);
	      Self::set_dihedral_coefficient(i1, 3, d4);
	    }
	  else if(parameter_type.compare("nonbond_params") == 0)
	    {
	      std::string p1, p2;
	      iss >> p1 >> p2;
	      unsigned i1 = Self::s_molecule_types[p1];
	      unsigned i2 = Self::s_molecule_types[p2];
	      FT d1, d2;
	      iss >> d1 >> d2;
	      Self::set_Lennard_Jones_attractive_constant(i1, i2, d1);
	      Self::set_Lennard_Jones_repulsive_constant(i1, i2, d2);
	    }
	}//end for
    }

    template <class CovalentStructure, class GetParticleName, class FT>
    bool
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::load(unsigned verbose, std::ostream& out)
    {
      std::ifstream in(Self::s_file_name.c_str());

      if(verbose > 0)
	out << "Force Field Parameters Loader statistics :" << std::endl;
      std::map<std::string, unsigned> secondary_structure_types;
      std::string parameter_type;
      std::vector<std::string> parameter_lines;
      while(!in.eof())
	{
	  std::string line;
	  std::getline(in, line);
	  
	  std::size_t comment = line.find_first_of(';');
	  if(comment != std::string::npos)
	    line = line.substr(0, comment);
	  if(line.find_first_not_of(' ') == std::string::npos)
	    continue;
	  
	  //parameters are organized by types : the loader parse the
	  //file and store the lines for a given parameter type. The
	  //parameters of a type are terminated either by another
	  //parameter type, either by the end of file. Then, each line
	  //is processed.

	  boost::regex pattern("\\[\\s*([^\\s]+)\\s*\\]");
	  boost::smatch res;
	  bool is_parameter_type = boost::regex_search(line, res, pattern);
	  if(is_parameter_type)
	    {
	      if(verbose > 0 && !parameter_lines.empty())
		out << "-- Loading " << parameter_lines.size() << " lines for " << parameter_type << std::endl;
	      this->parse_parameters_of_type(parameter_type, parameter_lines.begin(), parameter_lines.end(), secondary_structure_types);
	      parameter_lines.clear();
	      parameter_type = std::string(res[1].first, res[1].second);
	    }	  
	  else
	    {
	      parameter_lines.push_back(line);
	    }
	}//end while

      if(verbose > 0)
	out << "-- Loading " << parameter_lines.size() << " lines for " << parameter_type << std::endl;
      this->parse_parameters_of_type(parameter_type, parameter_lines.begin(), parameter_lines.end(), secondary_structure_types);
      
      in.close();

      //If not mentionned, set electrostatic charges to 0
      if(Self::s_electrostatic_charges.empty())
	Self::s_electrostatic_charges.resize(Self::s_nb_residue_types, 0);
      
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
    const FT&
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_equilibrium_bond_length(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q)
    {
      return Self::s_equilibrium_bond_length[Self::s_molecule_types[GetParticleName()(C, p)] ][Self::s_molecule_types[GetParticleName()(C, q)] ];
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    const FT&
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_bond_length_force_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q)
    {
      return Self::s_bond_length_force_constant[Self::s_molecule_types[GetParticleName()(C, p)] ][Self::s_molecule_types[GetParticleName()(C, q)] ];
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    const FT&
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_bond_length_funct(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q)
    {
      return Self::s_bond_length_funct[Self::s_molecule_types[GetParticleName()(C, p)] ][Self::s_molecule_types[GetParticleName()(C, q)] ];
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    const FT&
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_equilibrium_bond_angle(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r)
    {
      return Self::s_equilibrium_bond_angle[Self::s_molecule_types[GetParticleName()(C, p)] ][Self::s_molecule_types[GetParticleName()(C, q)] ][Self::s_molecule_types[GetParticleName()(C, r)] ];
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    const FT&
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_bond_angle_force_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r)
    {
      return Self::s_bond_angle_force_constant[Self::s_molecule_types[GetParticleName()(C, p)] ][Self::s_molecule_types[GetParticleName()(C, q)] ][Self::s_molecule_types[GetParticleName()(C, r)] ];
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    const FT&
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_bond_angle_funct(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r)
    {
      return Self::s_bond_angle_funct[Self::s_molecule_types[GetParticleName()(C, p)] ][Self::s_molecule_types[GetParticleName()(C, q)] ][Self::s_molecule_types[GetParticleName()(C, r)] ];
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    const FT&
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_equilibrium_torsion_angle(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t)
    {
      return Self::s_equilibrium_torsion_angle[Self::s_molecule_types[GetParticleName()(C, p)] ][Self::s_molecule_types[GetParticleName()(C, q)] ][Self::s_molecule_types[GetParticleName()(C, r)] ][Self::s_molecule_types[GetParticleName()(C, t)] ];
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    const FT&
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_torsion_angle_force_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t)
    {
      return Self::s_torsion_angle_force_constant[Self::s_molecule_types[GetParticleName()(C, p)] ][Self::s_molecule_types[GetParticleName()(C, q)] ][Self::s_molecule_types[GetParticleName()(C, r)] ][Self::s_molecule_types[GetParticleName()(C, t)] ];
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    int
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_torsion_barrier_periodicity(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t)
    {
      return Self::s_torsion_barrier_periodicity[Self::s_molecule_types[GetParticleName()(C, p)] ][Self::s_molecule_types[GetParticleName()(C, q)] ][Self::s_molecule_types[GetParticleName()(C, r)] ][Self::s_molecule_types[GetParticleName()(C, t)] ];
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    const FT&
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_torsion_angle_funct(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t)
    {
      return Self::s_torsion_angle_funct[Self::s_molecule_types[GetParticleName()(C, p)] ][Self::s_molecule_types[GetParticleName()(C, q)] ][Self::s_molecule_types[GetParticleName()(C, r)] ][Self::s_molecule_types[GetParticleName()(C, t)] ];
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    const FT&
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_dihedral_coefficient(const Covalent_structure& C, const Particle_rep& p, unsigned i)
    {
      assert(i < 4);
      return Self::s_dihedral_coefficients[Self::s_secondary_structure[p] ][i];
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    const FT&
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_Lennard_Jones_attractive_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q)
    {
      return Self::s_Lennard_Jones_attractive_constants[Self::s_molecule_types[GetParticleName()(C, p)]][Self::s_molecule_types[GetParticleName()(C, q)]];
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    const FT&
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_Lennard_Jones_repulsive_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q)
    {
      return Self::s_Lennard_Jones_repulsive_constants[Self::s_molecule_types[GetParticleName()(C, p)] ][Self::s_molecule_types[GetParticleName()(C, q)]];
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    const FT&
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_Lennard_Jones_epsilon_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q)
    {
      return Self::s_fudge_LJ_constant;
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    const FT&
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_electrostatic_charge(const Covalent_structure& C, const Particle_rep& p)
    {
      return Self::s_electrostatic_charges[Self::s_molecule_types[GetParticleName()(C, p)] ];
    }
      
    template <class CovalentStructure, class GetParticleName, class FT>
    const FT&
    T_Potential_energy_parameters<CovalentStructure, GetParticleName, FT>::
    get_electrostatic_epsilon_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q)
    {
      return Self::s_fudge_QQ_constant;
    }

  }//end namespace IO

}//end namespace SBL

#endif
