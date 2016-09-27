#ifndef _SBL_MODELS_POTENTIAL_ENERGY_PARAMETERS_BLN_HPP_
#define _SBL_MODELS_POTENTIAL_ENERGY_PARAMETERS_BLN_HPP_


#ifndef _SBL_MODULE_LOADER_BASE_HPP_
#include <SBL/IO/Loader_base.hpp>
#endif

#ifndef _BOOST_REGEX_HPP_
#define _BOOST_REGEX_HPP_
#include <boost/regex.hpp>
#endif

namespace SBL
{
  namespace Models
  {

    //We generalize this model so that it is also a loader. The loader
    //then can upload all the parameters. It has also to define the
    //accessors to the keys, with default accessors.

    //The concept PotentialEnergyParameters should inherits from
    //Loader_base and define static methods for accessing the
    //parameters. The static methods are used in the package class
    //Molecular_potential_energy for computing terms ofthe energy
    //function. There is no other requirement.

    //This is for BLN, just as example. Later, we will need to replace

    //List of classes    
    template <class CovalentStructure>
    struct T_Potential_energy_parameters_BLN;
    
    template <class CovalentStructure>
    class T_Potential_energy_parameters_BLN : public SBL::IO::Loader_base
    {

    public:

      typedef T_Potential_energy_parameters_BLN<CovalentStructure>     Self;

      typedef SBL::IO::Loader_base                                     Base;

      typedef CovalentStructure                                        Covalent_structure;

      typedef typename CovalentStructure::FT                           FT;

      typedef typename CovalentStructure::Particle_rep                 Particle_rep;

      //! \name Attributes
      //! @{
      
    private:

      //Input

      //! Input file name for this force field
      static std::string s_file_name;
      
      //Parameters

      //! Number of different residues
      static unsigned s_nb_residue_types;
      
      //! Number of secondary structure element tyeps
      static unsigned s_nb_sse_types;
      
      //! Sequence associated to the input BLN molecule : the integer corresponds to the particle type index in corresponding arrays.      
      static std::vector<unsigned> s_sequence;
      
      //! Secondary structure associated to the input BLN molecule : the integer corresponds to the secondary structure type index in corresponding arrays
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

      //! Defines the four coefficients for each secondary structure element.
      static std::vector<std::vector<FT> > s_dihedral_coefficients;
            
      //! For attractive vdW potential energy calculations
      static std::vector<std::vector<FT> > s_Lennard_Jones_attractive_constants;
      
      //! For repulsive vdW potential energy calculations
      static std::vector<std::vector<FT> > s_Lennard_Jones_repulsive_constants;
      
      static inline void set_equilibrium_bond_length(unsigned i, unsigned j, const FT& v);
      
      static inline void set_bond_length_force_constant(unsigned i, unsigned j, const FT& v);
      
      static inline void set_bond_length_funct(unsigned i, unsigned j, const FT& v);
      
      static inline void set_equilibrium_bond_angle(unsigned i, unsigned j, unsigned k, const FT& v);
      
      static inline void set_bond_angle_force_constant(unsigned i, unsigned j, unsigned k, const FT& v);
      
      static inline void set_bond_angle_funct(unsigned i, unsigned j, unsigned k, const FT& v);
      
      static inline void set_equilibrium_torsion_angle(unsigned i, unsigned j, unsigned k, unsigned l, const FT& v);
      
      static inline void set_torsion_angle_force_constant(unsigned i, unsigned j, unsigned k, unsigned l, const FT& v);
      
      static inline void set_torsion_angle_funct(unsigned i, unsigned j, unsigned k, unsigned l, const FT& v);
      
      static inline void set_dihedral_coefficient(unsigned i, unsigned j, const FT& v);
      
      static inline void set_Lennard_Jones_attractive_constant(unsigned i, unsigned j, const FT& v);

      static inline void set_Lennard_Jones_repulsive_constant(unsigned i, unsigned j, const FT& v);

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
      
      //! @}
      //! \name Default Build
      //! @{
      
    public:

      static inline void make_default(void);
      
      //! @}
      //! \name Accessors
      //! @{
      
    public:
      
      //Get string representation of the residue corresponding to p
      static inline std::string get_residue_name(const Covalent_structure& C, const Particle_rep& p);
      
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
      
      static inline const FT&  get_torsion_angle_funct(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t);

      //Defines the four coefficients for each secondary structure
      //element.
      static inline const FT&  get_dihedral_coefficient(const Covalent_structure& C, const Particle_rep& p, unsigned i);
      
      //For vdW potential energy calculations
      static inline const FT&  get_Lennard_Jones_attractive_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q);
      
      static inline const FT&  get_Lennard_Jones_repulsive_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q);      
      
      //! @}
      
    };//end struct T_Potential_energy_parameters_BLN

    //Implementation
      
    template <class CovalentStructure>
    std::string
    T_Potential_energy_parameters_BLN<CovalentStructure>::s_file_name = "";
      
    template <class CovalentStructure>
    unsigned
    T_Potential_energy_parameters_BLN<CovalentStructure>::s_nb_residue_types = 0; 
    
    template <class CovalentStructure>
    unsigned
    T_Potential_energy_parameters_BLN<CovalentStructure>::s_nb_sse_types = 0;
        
    template <class CovalentStructure>
    std::vector<unsigned>
    T_Potential_energy_parameters_BLN<CovalentStructure>::s_sequence;
            
    template <class CovalentStructure>
    std::vector<unsigned>
    T_Potential_energy_parameters_BLN<CovalentStructure>::s_secondary_structure;
                  
    template <class CovalentStructure>
    std::vector< std::vector< typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT> >
      T_Potential_energy_parameters_BLN<CovalentStructure>::s_equilibrium_bond_length;
    
    template <class CovalentStructure>
    std::vector< std::vector< typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT> >
    T_Potential_energy_parameters_BLN<CovalentStructure>::s_bond_length_force_constant;
    
    template <class CovalentStructure>
    std::vector< std::vector< typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT> >
    T_Potential_energy_parameters_BLN<CovalentStructure>::s_bond_length_funct;
      
    template <class CovalentStructure>
    std::vector< std::vector< std::vector< typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT> > >
    T_Potential_energy_parameters_BLN<CovalentStructure>::s_equilibrium_bond_angle;

    template <class CovalentStructure>
    std::vector< std::vector< std::vector< typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT> > >
    T_Potential_energy_parameters_BLN<CovalentStructure>::s_bond_angle_force_constant;

    template <class CovalentStructure>
    std::vector< std::vector< std::vector< typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT> > >
    T_Potential_energy_parameters_BLN<CovalentStructure>::s_bond_angle_funct;
    
    template <class CovalentStructure>
    std::vector< std::vector< std::vector< std::vector< typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT> > > >
    T_Potential_energy_parameters_BLN<CovalentStructure>::s_equilibrium_torsion_angle;

    template <class CovalentStructure>
    std::vector< std::vector< std::vector< std::vector< typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT> > > >
    T_Potential_energy_parameters_BLN<CovalentStructure>::s_torsion_angle_force_constant;
    
    template <class CovalentStructure>
    std::vector< std::vector< std::vector< std::vector< typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT> > > >
    T_Potential_energy_parameters_BLN<CovalentStructure>::s_torsion_angle_funct;
    
    template <class CovalentStructure>
    std::vector< std::vector< typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT> >
    T_Potential_energy_parameters_BLN<CovalentStructure>::s_dihedral_coefficients;

    template <class CovalentStructure>
    std::vector< std::vector< typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT> >
    T_Potential_energy_parameters_BLN<CovalentStructure>::s_Lennard_Jones_attractive_constants;
    
    template <class CovalentStructure>
    std::vector< std::vector< typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT> >
    T_Potential_energy_parameters_BLN<CovalentStructure>::s_Lennard_Jones_repulsive_constants;
    
    template <class CovalentStructure>
    boost::program_options::options_description
    T_Potential_energy_parameters_BLN<CovalentStructure>::add_options(void)const
    {

      boost::program_options::options_description options("BLN Force Fields Parameters loader");
      options.add_options()
	("parameters-filename",
	 boost::program_options::value<std::string>(&Self::s_file_name), 
	 "BLN Force Fields parameters file name.");

      return options;
    }

    template <class CovalentStructure>
    void
    T_Potential_energy_parameters_BLN<CovalentStructure>::set_equilibrium_bond_length(unsigned i, unsigned j, const FT& v)
    {
      if(Self::s_equilibrium_bond_length.empty())
	Self::s_equilibrium_bond_length.resize(Self::s_nb_residue_types,
					       std::vector<FT>(Self::s_nb_residue_types, 0));

      Self::s_equilibrium_bond_length[i][j] = v;
      Self::s_equilibrium_bond_length[j][i] = v;
    }

    template <class CovalentStructure>
    void
    T_Potential_energy_parameters_BLN<CovalentStructure>::set_bond_length_force_constant(unsigned i, unsigned j, const FT& v)
    {
      if(Self::s_bond_length_force_constant.empty())
	Self::s_bond_length_force_constant.resize(Self::s_nb_residue_types,
						  std::vector<FT>(Self::s_nb_residue_types, 0));

      
      Self::s_bond_length_force_constant[i][j] = v;
      Self::s_bond_length_force_constant[j][i] = v;
    }

    template <class CovalentStructure>
    void
    T_Potential_energy_parameters_BLN<CovalentStructure>::set_bond_length_funct(unsigned i, unsigned j, const FT& v)
    {
      if(Self::s_bond_length_funct.empty())
	Self::s_bond_length_funct.resize(Self::s_nb_residue_types,
					 std::vector<FT>(Self::s_nb_residue_types, 0));

      Self::s_bond_length_funct[i][j] = v;
      Self::s_bond_length_funct[j][i] = v;

    }

    template <class CovalentStructure>
    void
    T_Potential_energy_parameters_BLN<CovalentStructure>::set_equilibrium_bond_angle(unsigned i, unsigned j, unsigned k, const FT& v)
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

    template <class CovalentStructure>
    void
    T_Potential_energy_parameters_BLN<CovalentStructure>::set_bond_angle_force_constant(unsigned i, unsigned j, unsigned k, const FT& v)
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

    template <class CovalentStructure>
    void
    T_Potential_energy_parameters_BLN<CovalentStructure>::set_bond_angle_funct(unsigned i, unsigned j, unsigned k, const FT& v)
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

    template <class CovalentStructure>
    void
    T_Potential_energy_parameters_BLN<CovalentStructure>::set_equilibrium_torsion_angle(unsigned i, unsigned j, unsigned k, unsigned l, const FT& v)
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

    template <class CovalentStructure>
    void
    T_Potential_energy_parameters_BLN<CovalentStructure>::set_torsion_angle_force_constant(unsigned i, unsigned j, unsigned k, unsigned l, const FT& v)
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

    template <class CovalentStructure>
    void
    T_Potential_energy_parameters_BLN<CovalentStructure>::set_torsion_angle_funct(unsigned i, unsigned j, unsigned k, unsigned l, const FT& v)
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

    template <class CovalentStructure>
    void
    T_Potential_energy_parameters_BLN<CovalentStructure>::set_dihedral_coefficient(unsigned i, unsigned j, const FT& v)
    {
      if(Self::s_dihedral_coefficients.empty())
	Self::s_dihedral_coefficients.resize(Self::s_nb_sse_types, std::vector<FT>(4, 0));

      Self::s_dihedral_coefficients[i][j] = v;
    }

    template <class CovalentStructure>
    void
    T_Potential_energy_parameters_BLN<CovalentStructure>::set_Lennard_Jones_attractive_constant(unsigned i, unsigned j, const FT& v)
    {
      if(Self::s_Lennard_Jones_attractive_constants.empty())
	Self::s_Lennard_Jones_attractive_constants.resize(Self::s_nb_residue_types,
							  std::vector<FT>(Self::s_nb_residue_types, 0));
      
      Self::s_Lennard_Jones_attractive_constants[i][j] = v;
      Self::s_Lennard_Jones_attractive_constants[j][i] = v;
    }

    template <class CovalentStructure>
    void
    T_Potential_energy_parameters_BLN<CovalentStructure>::set_Lennard_Jones_repulsive_constant(unsigned i, unsigned j, const FT& v)
    {
      if(Self::s_Lennard_Jones_repulsive_constants.empty())
	Self::s_Lennard_Jones_repulsive_constants.resize(Self::s_nb_residue_types,
							 std::vector<FT>(Self::s_nb_residue_types, 0));
      
      Self::s_Lennard_Jones_repulsive_constants[i][j] = v;
      Self::s_Lennard_Jones_repulsive_constants[j][i] = v;
    }

    template <class CovalentStructure>
    bool
    T_Potential_energy_parameters_BLN<CovalentStructure>::load(unsigned verbose, std::ostream& out)
    {
      std::ifstream in(Self::s_file_name.c_str());

      std::map<std::string, unsigned> molecule_types;
      std::map<std::string, unsigned> secondary_structure_types;
      std::string parameter_type;
      while(!in.eof())
	{
	  std::string line;
	  std::getline(in, line);
	  
	  std::size_t comment = line.find_first_of(';');
	  if(comment != std::string::npos)
	    line = line.substr(0, comment);
	  if(line.find_first_not_of(' ') == std::string::npos)
	    continue;
	  

	  boost::regex pattern("\\[\\s*([^\\s]+)\\s*\\]");
	  boost::smatch res;
	  bool is_parameter_type = boost::regex_search(line, res, pattern);
	  if(is_parameter_type)
	    {
	      parameter_type = std::string(res[1].first, res[1].second);
	    }
	  else
	    {
	      std::istringstream iss(line);
	      if(parameter_type.compare("moleculetype") == 0)
		{
		  std::string name;
		  iss >> name;
		  molecule_types.insert(std::make_pair(name, Self::s_nb_residue_types));
		  Self::s_nb_residue_types++;
		}
	      else if(parameter_type.compare("sstype") == 0)
		{
		  std::string name;
		  iss >> name;
		  secondary_structure_types.insert(std::make_pair(name, Self::s_nb_sse_types));
		  Self::s_nb_sse_types++;
		}
	      else if(parameter_type.compare("sequence") == 0)
		{
		  std::string name;
		  iss >> name;
		  Self::s_sequence.push_back(molecule_types[name]);
		}
	      else if(parameter_type.compare("secondary_structure") == 0)
		{
		  std::string name;
		  iss >> name;
		  Self::s_secondary_structure.push_back(secondary_structure_types[name]);
		}
	      else if(parameter_type.compare("bonds") == 0)
		{		  
		  std::string p1, p2;
		  iss >> p1 >> p2;
		  unsigned i1 = molecule_types[p1];
		  unsigned i2 = molecule_types[p2];
		  FT d1, d2, d3;
		  iss >> d1 >> d2 >> d3;
		  Self::set_bond_length_funct(i1, i2, d1);
		  Self::set_equilibrium_bond_length(i1, i2, d2);
		  Self::set_bond_length_force_constant(i1, i2, d3);
		}
	      else if(parameter_type.compare("angles") == 0)
		{		  
		  std::string p1, p2, p3;
		  iss >> p1 >> p2 >> p3;
		  unsigned i1 = molecule_types[p1];
		  unsigned i2 = molecule_types[p2];
		  unsigned i3 = molecule_types[p3];
		  FT d1, d2, d3;
		  iss >> d1 >> d2 >> d3;
		  Self::set_bond_angle_funct(i1, i2, i3, d1);
		  Self::set_equilibrium_bond_angle(i1, i2, i3, d2);
		  Self::set_bond_angle_force_constant(i1, i2, i3, d3);
		}
	      else if(parameter_type.compare("dihedrals") == 0)
		{		  
		  std::string p1, p2, p3, p4;
		  iss >> p1 >> p2 >> p3 >> p4;
		  unsigned i1 = molecule_types[p1];
		  unsigned i2 = molecule_types[p2];
		  unsigned i3 = molecule_types[p3];
		  unsigned i4 = molecule_types[p4];
		  FT d1, d2, d3;
		  iss >> d1 >> d2 >> d3;
		  Self::set_torsion_angle_funct(i1, i2, i3, i4, d1);
		  Self::set_equilibrium_torsion_angle(i1, i2, i3, i4, d2);
		  Self::set_torsion_angle_force_constant(i1, i2, i3, i4, d3);
		  
		  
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
		  unsigned i1 = molecule_types[p1];
		  unsigned i2 = molecule_types[p2];
		  FT d1, d2;
		  iss >> d1 >> d2;
		  Self::set_Lennard_Jones_attractive_constant(i1, i2, d1);
		  Self::set_Lennard_Jones_repulsive_constant(i1, i2, d2);
		}

	    }//end else
	}//end while

      in.close();
    }


    template <class CovalentStructure>
    bool
    T_Potential_energy_parameters_BLN<CovalentStructure>::check_options(std::string& message)const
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

    template <class CovalentStructure>
    std::string
    T_Potential_energy_parameters_BLN<CovalentStructure>::get_output_prefix(void)const
    {
      boost::filesystem::path path(Self::s_file_name);
      std::ostringstream prefix_oss;
      prefix_oss << "_parameters_filename_"  << path.stem().string() << "_";
      return prefix_oss.str();
    }

    template <class CovalentStructure>
    std::string
    T_Potential_energy_parameters_BLN<CovalentStructure>::get_name(void)const
    {
      return "SBL::Models::T_Potential_energy_parameters_BLN";
    }
    
    template <class CovalentStructure>
    void
    T_Potential_energy_parameters_BLN<CovalentStructure>::
    set_file_name(const std::string& file_name)
    {
      Self::s_file_name = file_name;
    }

    
    template <class CovalentStructure>
    void
    T_Potential_energy_parameters_BLN<CovalentStructure>:: make_default(void)
    {
      Self::s_nb_residue_types = 3;
      //0 : B, 1 : L, 2 : N
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(2);
      Self::s_sequence.push_back(2);
      Self::s_sequence.push_back(2);
      Self::s_sequence.push_back(1);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(1);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(1);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(1);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(2);
      Self::s_sequence.push_back(2);
      Self::s_sequence.push_back(2);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(2);
      Self::s_sequence.push_back(2);
      Self::s_sequence.push_back(2);
      Self::s_sequence.push_back(1);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(1);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(1);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(1);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(2);
      Self::s_sequence.push_back(2);
      Self::s_sequence.push_back(2);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(2);
      Self::s_sequence.push_back(2);
      Self::s_sequence.push_back(2);
      Self::s_sequence.push_back(1);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(1);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(1);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(1);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(1);
      Self::s_sequence.push_back(0);
      Self::s_sequence.push_back(1);

      Self::s_nb_sse_types = 3;
      //0 : H, 1 : E, 2 : T
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(2);
      Self::s_secondary_structure.push_back(2);
      Self::s_secondary_structure.push_back(2);
      Self::s_secondary_structure.push_back(2);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(2);
      Self::s_secondary_structure.push_back(2);
      Self::s_secondary_structure.push_back(2);
      Self::s_secondary_structure.push_back(2);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(2);
      Self::s_secondary_structure.push_back(2);
      Self::s_secondary_structure.push_back(2);
      Self::s_secondary_structure.push_back(2);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(2);
      Self::s_secondary_structure.push_back(2);
      Self::s_secondary_structure.push_back(2);
      Self::s_secondary_structure.push_back(2);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(2);
      Self::s_secondary_structure.push_back(2);
      Self::s_secondary_structure.push_back(2);
      Self::s_secondary_structure.push_back(2);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);
      Self::s_secondary_structure.push_back(1);

      Self::set_bond_length_funct(0, 0, 1);
      Self::set_bond_length_funct(0, 1, 1);
      Self::set_bond_length_funct(0, 2, 1);
      Self::set_bond_length_funct(1, 1, 1);
      Self::set_bond_length_funct(1, 2, 1);
      Self::set_bond_length_funct(2, 2, 1);

      Self::set_equilibrium_bond_length(0, 0, 1);
      Self::set_equilibrium_bond_length(0, 1, 1);
      Self::set_equilibrium_bond_length(0, 2, 1);
      Self::set_equilibrium_bond_length(1, 1, 1);
      Self::set_equilibrium_bond_length(1, 2, 1);
      Self::set_equilibrium_bond_length(2, 2, 1);

      Self::set_bond_length_force_constant(0, 0, 115.6);
      Self::set_bond_length_force_constant(0, 1, 115.6);
      Self::set_bond_length_force_constant(0, 2, 115.6);
      Self::set_bond_length_force_constant(1, 1, 115.6);
      Self::set_bond_length_force_constant(1, 2, 115.6);
      Self::set_bond_length_force_constant(2, 2, 115.6);


      Self::set_bond_angle_funct(0, 0, 0, 1);
      Self::set_bond_angle_funct(0, 0, 1, 1);
      Self::set_bond_angle_funct(0, 0, 2, 1);
      Self::set_bond_angle_funct(0, 1, 1, 1);
      Self::set_bond_angle_funct(0, 1, 2, 1);
      Self::set_bond_angle_funct(0, 2, 2, 1);
      Self::set_bond_angle_funct(1, 1, 1, 1);
      Self::set_bond_angle_funct(1, 1, 2, 1);
      Self::set_bond_angle_funct(1, 2, 2, 1);
      Self::set_bond_angle_funct(2, 2, 2, 1);

      Self::set_equilibrium_bond_angle(0, 0, 0, 1.8326);
      Self::set_equilibrium_bond_angle(0, 0, 1, 1.8326);
      Self::set_equilibrium_bond_angle(0, 0, 2, 1.8326);
      Self::set_equilibrium_bond_angle(0, 1, 1, 1.8326);
      Self::set_equilibrium_bond_angle(0, 1, 2, 1.8326);
      Self::set_equilibrium_bond_angle(0, 2, 2, 1.8326);
      Self::set_equilibrium_bond_angle(1, 1, 1, 1.8326);
      Self::set_equilibrium_bond_angle(1, 1, 2, 1.8326);
      Self::set_equilibrium_bond_angle(1, 2, 2, 1.8326);
      Self::set_equilibrium_bond_angle(2, 2, 2, 1.8326);

      Self::set_bond_angle_force_constant(0, 0, 0, 10);
      Self::set_bond_angle_force_constant(0, 0, 1, 10);
      Self::set_bond_angle_force_constant(0, 0, 2, 10);
      Self::set_bond_angle_force_constant(0, 1, 1, 10);
      Self::set_bond_angle_force_constant(0, 1, 2, 10);
      Self::set_bond_angle_force_constant(0, 2, 2, 10);
      Self::set_bond_angle_force_constant(1, 1, 1, 10);
      Self::set_bond_angle_force_constant(1, 1, 2, 10);
      Self::set_bond_angle_force_constant(1, 2, 2, 10);
      Self::set_bond_angle_force_constant(2, 2, 2, 10);

      Self::set_dihedral_coefficient(0, 0, 1.2);
      Self::set_dihedral_coefficient(0, 1, 0);
      Self::set_dihedral_coefficient(0, 2, 1.2);
      Self::set_dihedral_coefficient(0, 3, 0);
      Self::set_dihedral_coefficient(1, 0, 1.2);
      Self::set_dihedral_coefficient(1, 1, 0);
      Self::set_dihedral_coefficient(1, 2, 1.2);
      Self::set_dihedral_coefficient(1, 3, 0);
      Self::set_dihedral_coefficient(2, 0, 0);
      Self::set_dihedral_coefficient(2, 1, 0);
      Self::set_dihedral_coefficient(2, 2, 0.2);
      Self::set_dihedral_coefficient(2, 3, 0);
      
      Self::set_Lennard_Jones_attractive_constant(0, 0, -1);
      Self::set_Lennard_Jones_attractive_constant(0, 1, 2./3.);
      Self::set_Lennard_Jones_attractive_constant(0, 2, 0);
      Self::set_Lennard_Jones_attractive_constant(1, 1, 2./3.);
      Self::set_Lennard_Jones_attractive_constant(1, 2, 0);
      Self::set_Lennard_Jones_attractive_constant(2, 2, 0);
      
      Self::set_Lennard_Jones_repulsive_constant(0, 0, 1);
      Self::set_Lennard_Jones_repulsive_constant(0, 1, 2./3.);
      Self::set_Lennard_Jones_repulsive_constant(0, 2, 1);
      Self::set_Lennard_Jones_repulsive_constant(1, 1, 2./3.);
      Self::set_Lennard_Jones_repulsive_constant(1, 2, 1);
      Self::set_Lennard_Jones_repulsive_constant(2, 2, 1);
      
    }
    
    template <class CovalentStructure>
    std::string
    T_Potential_energy_parameters_BLN<CovalentStructure>::
    get_residue_name(const Covalent_structure& C, const Particle_rep& p)
    {
      switch(Self::s_sequence[p])
	{
	case 0 : return "ASX"; break;
	case 1 : return "LEU"; break;
	case 2 : return "ASN"; break;
	}
      assert(false);
      return "";
    }

    template <class CovalentStructure>
    const typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT&
    T_Potential_energy_parameters_BLN<CovalentStructure>::
    get_equilibrium_bond_length(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q)
    {
      return Self::s_equilibrium_bond_length[Self::s_sequence[p] ][Self::s_sequence[q] ];
    }
      
    template <class CovalentStructure>
    const typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT&
    T_Potential_energy_parameters_BLN<CovalentStructure>::
    get_bond_length_force_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q)
    {
      return Self::s_bond_length_force_constant[Self::s_sequence[p] ][Self::s_sequence[q] ];
    }
      
    template <class CovalentStructure>
    const typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT&
    T_Potential_energy_parameters_BLN<CovalentStructure>::
    get_bond_length_funct(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q)
    {
      return Self::s_bond_length_funct[Self::s_sequence[p] ][Self::s_sequence[q] ];
    }
      
    template <class CovalentStructure>
    const typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT&
    T_Potential_energy_parameters_BLN<CovalentStructure>::
    get_equilibrium_bond_angle(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r)
    {
      return Self::s_equilibrium_bond_angle[Self::s_sequence[p] ][Self::s_sequence[q] ][Self::s_sequence[r] ];
    }
      
    template <class CovalentStructure>
    const typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT&
    T_Potential_energy_parameters_BLN<CovalentStructure>::
    get_bond_angle_force_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r)
    {
      return Self::s_bond_angle_force_constant[Self::s_sequence[p] ][Self::s_sequence[q] ][Self::s_sequence[r] ];
    }
      
    template <class CovalentStructure>
    const typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT&
    T_Potential_energy_parameters_BLN<CovalentStructure>::
    get_bond_angle_funct(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r)
    {
      return Self::s_bond_angle_funct[Self::s_sequence[p] ][Self::s_sequence[q] ][Self::s_sequence[r] ];
    }
      
    template <class CovalentStructure>
    const typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT&
    T_Potential_energy_parameters_BLN<CovalentStructure>::
    get_equilibrium_torsion_angle(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t)
    {
      return Self::s_equilibrium_torsion_angle[Self::s_sequence[p] ][Self::s_sequence[q] ][Self::s_sequence[r] ][Self::s_sequence[t] ];
    }
      
    template <class CovalentStructure>
    const typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT&
    T_Potential_energy_parameters_BLN<CovalentStructure>::
    get_torsion_angle_force_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t)
    {
      return Self::s_torsion_angle_force_constant[Self::s_sequence[p] ][Self::s_sequence[q] ][Self::s_sequence[r] ][Self::s_sequence[t] ];
    }
      
    template <class CovalentStructure>
    const typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT&
    T_Potential_energy_parameters_BLN<CovalentStructure>::
    get_torsion_angle_funct(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r, const Particle_rep& t)
    {
      return Self::s_torsion_angle_funct[Self::s_sequence[p] ][Self::s_sequence[q] ][Self::s_sequence[r] ][Self::s_sequence[t] ];
    }
      
    template <class CovalentStructure>
    const typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT&
    T_Potential_energy_parameters_BLN<CovalentStructure>::
    get_dihedral_coefficient(const Covalent_structure& C, const Particle_rep& p, unsigned i)
    {
      assert(i < 4);
      return Self::s_dihedral_coefficients[Self::s_secondary_structure[p] ][i];
    }
      
    template <class CovalentStructure>
    const typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT&
    T_Potential_energy_parameters_BLN<CovalentStructure>::
    get_Lennard_Jones_attractive_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q)
    {
      return Self::s_Lennard_Jones_attractive_constants[Self::s_sequence[p]][Self::s_sequence[q]];
    }
      
    template <class CovalentStructure>
    const typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT&
    T_Potential_energy_parameters_BLN<CovalentStructure>::
    get_Lennard_Jones_repulsive_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q)
    {
      return Self::s_Lennard_Jones_repulsive_constants[Self::s_sequence[p]][Self::s_sequence[q]];
    }

  }//end namespace Models

}//end namespace SBL

#endif
