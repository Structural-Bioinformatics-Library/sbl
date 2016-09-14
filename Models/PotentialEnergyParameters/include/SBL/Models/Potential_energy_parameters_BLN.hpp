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

      static std::string s_file_name;
      
      //Parameters
      
      //Sequence associated to the input BLN molecule : the integer
      //corresponds to the particle type index in corresponding
      //arrays.
      static std::vector<unsigned> s_sequence;
      
      //Secondary structure associated to the input BLN molecule : the
      //integer corresponds to the secondary structure type index in
      //corresponding arrays
      static std::vector<unsigned> s_secondary_structure;
      
      //For bond length potential energy calculations
      static std::vector<std::vector<FT> > s_equilibrium_bond_length;
      //name rk_r/2 in Wales code
      static FT s_bond_length_force_constant;
      
      //For bond angle potential energy calculations
      static std::vector< std::vector<std::vector<FT> > > s_equilibrium_bond_angle;
      //name rk_theta/2 in Wales code
      static FT s_bond_angle_force_constant;

      //For torsion angle potential energy calculations

      //Defines the four coefficients for each secondary structure
      //element.
      static std::vector<std::vector<FT> > s_dihedral_coefficients;
            
      //For vdW potential energy calculations
      static std::vector<std::vector<FT> > s_Lennard_Jones_attractive_constants;
      static std::vector<std::vector<FT> > s_Lennard_Jones_repulsive_constants;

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
      //! \name Accessors
      //! @{
      
    public:
      
      //For bond length potential energy calculations
      static inline const FT& get_equilibrium_bond_length(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q);
      
      //name rk_r/2 in Wales code
      static inline const FT&  get_bond_length_force_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q);
      
      //For bond angle potential energy calculations
      static inline const FT&  get_equilibrium_bond_angle(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r);
      
      //name rk_theta/2 in Wales code
      static inline const FT&  get_bond_angle_force_constant(const Covalent_structure& C, const Particle_rep& p, const Particle_rep& q, const Particle_rep& r);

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
    T_Potential_energy_parameters_BLN<CovalentStructure>::
    s_file_name = "";
        
    template <class CovalentStructure>
    std::vector<unsigned>
    T_Potential_energy_parameters_BLN<CovalentStructure>::
    s_sequence;
    
    template <class CovalentStructure>
    std::vector<unsigned>
    T_Potential_energy_parameters_BLN<CovalentStructure>::
    s_secondary_structure;
                  
    template <class CovalentStructure>
    std::vector< std::vector< typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT> >
      T_Potential_energy_parameters_BLN<CovalentStructure>::
    s_equilibrium_bond_length;
    
    template <class CovalentStructure>
    typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT
    T_Potential_energy_parameters_BLN<CovalentStructure>::
    s_bond_length_force_constant = 0;
      
    template <class CovalentStructure>
    std::vector< std::vector< std::vector< typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT> > >
    T_Potential_energy_parameters_BLN<CovalentStructure>::
    s_equilibrium_bond_angle;

    template <class CovalentStructure>
    typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT
    T_Potential_energy_parameters_BLN<CovalentStructure>::
    s_bond_angle_force_constant = 0;
    
    template <class CovalentStructure>
    std::vector< std::vector< typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT> >
    T_Potential_energy_parameters_BLN<CovalentStructure>::
    s_dihedral_coefficients;

    template <class CovalentStructure>
    std::vector< std::vector< typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT> >
    T_Potential_energy_parameters_BLN<CovalentStructure>::
    s_Lennard_Jones_attractive_constants;
    
    template <class CovalentStructure>
    std::vector< std::vector< typename T_Potential_energy_parameters_BLN<CovalentStructure>::FT> >
    T_Potential_energy_parameters_BLN<CovalentStructure>::
    s_Lennard_Jones_repulsive_constants;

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
    bool
    T_Potential_energy_parameters_BLN<CovalentStructure>::load(unsigned verbose, std::ostream& out)
    {
      std::ifstream in(Self::s_file_name.c_str());

      std::map<char, unsigned> particle_names;
      std::map<char, unsigned> secondary_structure_names;
      while(!in.eof())
	{
	  std::string line;;
	  std::getline(in, line);
	  
	  std::size_t comment = line.find_first_of(';');
	  if(comment != std::string::npos)
	    line = line.substr(0, comment);
	  if(line.find_first_not_of(' ') == std::string::npos)
	    continue;
	  

	  boost::regex pattern("\\[\\s*([^\\s]+)\\s*\\]");
	  boost::smatch res;
	  bool is_parameter_type = boost::regex_search(line, res, pattern);
	  std::string parameter_type;
	  if(is_parameter_type)
	    parameter_type = std::string(res[1].first, res[1].second); 
	    
	  std::cout << parameter_type << std::endl;
	  
	  if(parameter_type.compare("particle_names") == 0)
	    {
	      unsigned nb;
	      in >> nb;
	      for(unsigned i = 0; i < nb; i++)
		{
		  std::string name;
		  in >> name;
		  particle_names.insert(std::make_pair(name[0], i));
		}
	    }
	  else if(parameter_type.compare("sequence") == 0)
	    {
	      unsigned nb;
	      in >> nb;
	      for(unsigned i = 0; i < nb; i++)
		{
		  std::string name;
		  in >> name;
		  Self::s_sequence.push_back(particle_names[name[0]]);
		}
	    }
	  else if(parameter_type.compare("secondary_structure_names") == 0)
	    {
	      unsigned nb;
	      in >> nb;
	      for(unsigned i = 0; i < nb; i++)
		{
		  std::string name;
		  in >> name;
		  secondary_structure_names.insert(std::make_pair(name[0], i));
		}
	    }
	  else if(parameter_type.compare("secondary_structure") == 0)
	    {
	      unsigned nb;
	      in >> nb;
	      for(unsigned i = 0; i < nb; i++)
		{
		  std::string name;
		  in >> name;
		  Self::s_secondary_structure.push_back(secondary_structure_names[name[0]]);
		}
	    }
	  else if(parameter_type.compare("equilibrium_bond_length") == 0)
	    {
	      Self::s_equilibrium_bond_length.resize(particle_names.size(),
						     std::vector<FT>(particle_names.size(), 0));
	      for(unsigned i = 0; i < particle_names.size()*(particle_names.size() + 1)/2; i++)
		{
		  std::string p1, p2;
		  in >> p1 >> p2;
		  unsigned i1 = particle_names[p1[0] ];
		  unsigned i2 = particle_names[p2[0] ];
		  in >> Self::s_equilibrium_bond_length[i1][i2];
		  Self::s_equilibrium_bond_length[i2][i1] = Self::s_equilibrium_bond_length[i1][i2];
		}
	    }
	  else if(parameter_type.compare("bond_length_force_constant") == 0)
	    {
	      in >> Self::s_bond_length_force_constant;
	    }
	  else if(parameter_type.compare("equilibrium_bond_angle") == 0)
	    {
	      Self::s_equilibrium_bond_angle.resize(particle_names.size(),
						    std::vector< std::vector<FT> >(particle_names.size(),
										   std::vector<FT>(particle_names.size(), 0)));
	      
	      for(unsigned i = 0; i < particle_names.size()*(particle_names.size() + 1)*(particle_names.size() + 2)/6; i++)
		{
		  std::string p1, p2, p3;
		  in >> p1 >> p2 >> p3;
		  unsigned i1 = particle_names[p1[0]];
		  unsigned i2 = particle_names[p2[0]];
		  unsigned i3 = particle_names[p3[0]];
		  in >> Self::s_equilibrium_bond_angle[i1][i2][i3];
		  Self::s_equilibrium_bond_angle[i1][i3][i2] = Self::s_equilibrium_bond_angle[i1][i2][i3];
		  Self::s_equilibrium_bond_angle[i2][i1][i3] = Self::s_equilibrium_bond_angle[i1][i2][i3];
		  Self::s_equilibrium_bond_angle[i2][i3][i1] = Self::s_equilibrium_bond_angle[i1][i2][i3];
		  Self::s_equilibrium_bond_angle[i3][i1][i2] = Self::s_equilibrium_bond_angle[i1][i2][i3];
		  Self::s_equilibrium_bond_angle[i3][i2][i1] = Self::s_equilibrium_bond_angle[i1][i2][i3];
		}
	    }
	  else if(parameter_type.compare("bond_angle_force_constant") == 0)
	    {
	      in >> Self::s_bond_angle_force_constant;
	    }
	  else if(parameter_type.compare("dihedral_coefficients") == 0)
	    {
	      Self::s_dihedral_coefficients.resize(secondary_structure_names.size(),
						   std::vector<FT>(4, 0));
	      for(unsigned i = 0; i < secondary_structure_names.size(); i++)
		{
		  std::string p1;
		  in >> p1;
		  unsigned i1 = secondary_structure_names[p1[0] ];
		  in >> Self::s_dihedral_coefficients[i1][0];
		  in >> Self::s_dihedral_coefficients[i1][1];
		  in >> Self::s_dihedral_coefficients[i1][2];
		  in >> Self::s_dihedral_coefficients[i1][3];
		}

	    }
	  else if(parameter_type.compare("nonbond_params") == 0)
	    {
	      Self::s_Lennard_Jones_attractive_constants.resize(particle_names.size(),
								std::vector<FT>(particle_names.size(), 0));
	      Self::s_Lennard_Jones_repulsive_constants.resize(particle_names.size(),
							       std::vector<FT>(particle_names.size(), 0));
	      for(unsigned i = 0; i < particle_names.size()*(particle_names.size() + 1)/2; i++)
		{
		  std::string p1, p2;
		  in >> p1 >> p2;
		  unsigned i1 = particle_names[p1[0] ];
		  unsigned i2 = particle_names[p2[0] ];
		  in >> Self::s_Lennard_Jones_attractive_constants[i1][i2] >> Self::s_Lennard_Jones_repulsive_constants[i1][i2];
		  Self::s_Lennard_Jones_attractive_constants[i2][i1] = Self::s_Lennard_Jones_attractive_constants[i1][i2];
		  Self::s_Lennard_Jones_repulsive_constants[i2][i1] = Self::s_Lennard_Jones_repulsive_constants[i1][i2];
		}

	    }
	}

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
	  oss << " You have to provide a input file name.";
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
      return Self::s_bond_length_force_constant;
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
      return Self::s_bond_angle_force_constant;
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
