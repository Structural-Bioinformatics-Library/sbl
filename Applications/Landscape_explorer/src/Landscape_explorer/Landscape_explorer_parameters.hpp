#include <CGAL/Cartesian.h>
#include <SBL/Models/BLN_conformation.hpp>
#include <SBL/Models/Elevated_sample.hpp>
#include <SBL/Models/Sample_manipulators.hpp>
#include <SBL/Modules/Module_based_workflow.hpp>

//List of classes
template <class FT>
class T_Landscape_explorer_parameters_default;
template <class FT>
class T_Landscape_explorer_parameters_with_reinit;
template <class FT, class ELSampleRep>
class T_Landscape_explorer_parameters_with_memory;

template <class FT>
class T_Landscape_explorer_parameters_default : public SBL::IO::Loader_base
{

public:

  typedef T_Landscape_explorer_parameters_default<FT> Self;

  typedef SBL::IO::Loader_base                        Base;
  
private:

  static FT     s_temperature_init;

  static FT     s_displace_delta_init;

  FT            m_temperature;

  FT            m_displace_delta;
  
public:

  inline boost::program_options::options_description add_options(void)const
  {
      boost::program_options::options_description options("Landscape Explorer Parameters (Default)");

      options.add_options()
	("temperature", boost::program_options::value<FT>(&Self::s_temperature_init)->default_value(2), "Initial temperature to start with.")
	("displace-delta", boost::program_options::value<FT>(&Self::s_displace_delta_init)->default_value(0.2), "Radius of the sphere from which a sample is extended.");

      return options;
  }

  inline bool load(unsigned verbose, std::ostream& out)
  {
    this->m_temperature = Self::s_temperature_init;
    this->m_displace_delta = Self::s_displace_delta_init;
    return true;
  }

  inline bool check_options(std::string& message)const
  {
    std::ostringstream oss;
    if(Self::s_displace_delta_init <= 0)
      {
	oss << "Error: displace delta should be strictely positive but is " << Self::s_displace_delta_init << std::endl;
	return false;
      }
    return true;
  }

  inline std::string get_name(void)const
  {
    return "Landscape_explorer";
  }

  inline std::string get_output_prefix(void)const
  {
    std::ostringstream oss;
    oss << "_temperature_" << Self::s_temperature_init << "_";
    oss << "_displace_delta_" << Self::s_displace_delta_init << "_";
    std::string prefix = oss.str();
    while(prefix.find_first_of('.') != std::string::npos)
      prefix.replace(prefix.find_first_of('.'), 1, "_dot_");
    return prefix;
  }

  template <class SampledLandscapeDS>
  inline void update_after_selection(SampledLandscapeDS& landscape, typename SampledLandscapeDS::EL_sample_rep s)
  {
    //no update
  }

  template <class SampledLandscapeDS>
  inline void update_after_insertion(SampledLandscapeDS& landscape, typename SampledLandscapeDS::EL_sample_rep s)
  {
    //no update
  }

  template <class SampledLandscapeDS>
  inline void update_after_acceptance_test(SampledLandscapeDS& landscape, typename SampledLandscapeDS::EL_sample_rep s)
  {
    //no update
  }
  
  template <class SampledLandscapeDS>
  inline const FT& get_temperature(SampledLandscapeDS& landscape)const
  {
    return this->m_temperature;
  }
  template <class SampledLandscapeDS>
  inline void set_temperature(SampledLandscapeDS& landscape, const FT& temperature)
  {
    this->m_temperature = temperature;
  }
  template <class SampledLandscapeDS>
  inline const FT& get_displace_delta(SampledLandscapeDS& landscape)const
  {
    return this->m_displace_delta;
  }
  template <class SampledLandscapeDS>
  inline void set_displace_delta(SampledLandscapeDS& landscape, const FT& displace_delta)
  {
    this->m_displace_delta = displace_delta;
  }

};//end class T_Landscape_explorer_parameters_default

//Implementation

template <class FT>
FT T_Landscape_explorer_parameters_default<FT>::s_temperature_init = 2;

template <class FT>
FT T_Landscape_explorer_parameters_default<FT>::s_displace_delta_init = 0.2;




template <class FT>
class T_Landscape_explorer_parameters_with_reinit : public SBL::IO::Loader_base
{

public:

  typedef T_Landscape_explorer_parameters_with_reinit<FT> Self;

  typedef SBL::IO::Loader_base                        Base;
  
private:

  static FT     s_temperature_init;

  static FT     s_displace_delta_init;

  static unsigned s_reinit_number;

  FT            m_temperature;

  FT            m_displace_delta;
  
public:

  inline boost::program_options::options_description add_options(void)const
  {
      boost::program_options::options_description options("Landscape Explorer Parameters (With Default Reinit)");

      options.add_options()
	("temperature", boost::program_options::value<FT>(&Self::s_temperature_init)->default_value(2), "Initial temperature to start with.")
	("displace-delta", boost::program_options::value<FT>(&Self::s_displace_delta_init)->default_value(0.2), "Radius of the sphere from which a sample is extended.")
	("reinit-number", boost::program_options::value<unsigned>(&Self::s_reinit_number)->default_value(0), "Reinitialize all the parameters to their initial value each N samples (0 means never).");

      return options;
  }

  inline bool load(unsigned verbose, std::ostream& out)
  {
    this->m_temperature = Self::s_temperature_init;
    this->m_displace_delta = Self::s_displace_delta_init;
    return true;
  }

  inline bool check_options(std::string& message)const
  {
    std::ostringstream oss;
    if(Self::s_displace_delta_init <= 0)
      {
	oss << "Error: displace delta should be strictely positive but is " << Self::s_displace_delta_init << std::endl;
	return false;
      }
    return true;
  }

  inline std::string get_name(void)const
  {
    return "Landscape_explorer";
  }

  inline std::string get_output_prefix(void)const
  {
    std::ostringstream oss;
    oss << "_temperature_" << Self::s_temperature_init << "_";
    oss << "_displace_delta_" << Self::s_displace_delta_init << "_";
    if(Self::s_reinit_number > 0)
      oss << "_reinit_number_" << Self::s_reinit_number << "_";
    std::string prefix = oss.str();
    while(prefix.find_first_of('.') != std::string::npos)
      prefix.replace(prefix.find_first_of('.'), 1, "_dot_");
    return prefix;
  }


  template <class SampledLandscapeDS>
  inline void update_after_selection(SampledLandscapeDS& landscape, typename SampledLandscapeDS::EL_sample_rep s)
  {
    //no update
  }

  template <class SampledLandscapeDS>
  inline void update_after_insertion(SampledLandscapeDS& landscape, typename SampledLandscapeDS::EL_sample_rep s)
  {
    if(landscape.get_number_of_samples() > 0 && landscape.get_number_of_samples() % Self::s_reinit_number == 0)
      {
	this->m_temperature = Self::s_temperature_init;
	this->m_displace_delta = Self::s_displace_delta_init;
      }
  }

  template <class SampledLandscapeDS>
  inline void update_after_acceptance_test(SampledLandscapeDS& landscape, typename SampledLandscapeDS::EL_sample_rep s)
  {
    //no update
  }

  template <class SampledLandscapeDS>
  inline const FT& get_temperature(SampledLandscapeDS& landscape)const
  {
    return this->m_temperature;
  }
  template <class SampledLandscapeDS>
  inline void set_temperature(SampledLandscapeDS& landscape, const FT& temperature)
  {
    this->m_temperature = temperature;
  }
  template <class SampledLandscapeDS>
  inline const FT& get_displace_delta(SampledLandscapeDS& landscape)const
  {
    return this->m_displace_delta;
  }
  template <class SampledLandscapeDS>
  inline void set_displace_delta(SampledLandscapeDS& landscape, const FT& displace_delta)
  {
    this->m_displace_delta = displace_delta;
  }

};//end class T_Landscape_explorer_parameters_with_reinit

//Implementation

template <class FT>
FT T_Landscape_explorer_parameters_with_reinit<FT>::s_temperature_init = 2;

template <class FT>
FT T_Landscape_explorer_parameters_with_reinit<FT>::s_displace_delta_init = 0.2;

template <class FT>
unsigned T_Landscape_explorer_parameters_with_reinit<FT>::s_reinit_number = 0;




template <class FT, class ELSampleRep>
class T_Landscape_explorer_parameters_with_memory : public SBL::IO::Loader_base
{

public:

  typedef T_Landscape_explorer_parameters_with_memory<FT, ELSampleRep> Self;

  typedef SBL::IO::Loader_base                        Base;

  typedef std::map<ELSampleRep, FT>                   Sample_to_value_map;
  
private:

  static FT     s_temperature_init;

  static FT     s_displace_delta_init;

  Sample_to_value_map m_temperature_map;

  Sample_to_value_map m_displace_delta_map;
  
  FT            m_temperature;

  FT            m_displace_delta;
  
public:

  inline boost::program_options::options_description add_options(void)const
  {
      boost::program_options::options_description options("Landscape Explorer Parameters (With Memory)");

      options.add_options()
	("temperature", boost::program_options::value<FT>(&Self::s_temperature_init)->default_value(2), "Initial temperature to start with.")
	("displace-delta", boost::program_options::value<FT>(&Self::s_displace_delta_init)->default_value(0.2), "Radius of the sphere from which a sample is extended.");

      return options;
  }

  inline bool load(unsigned verbose, std::ostream& out)
  {
    this->m_temperature = Self::s_temperature_init;
    this->m_displace_delta = Self::s_displace_delta_init;
    return true;
  }

  inline bool check_options(std::string& message)const
  {
    std::ostringstream oss;
    if(Self::s_displace_delta_init <= 0)
      {
	oss << "Error: displace delta should be strictely positive but is " << Self::s_displace_delta_init << std::endl;
	return false;
      }
    return true;
  }

  inline std::string get_name(void)const
  {
    return "Landscape_explorer";
  }

  inline std::string get_output_prefix(void)const
  {
    std::ostringstream oss;
    oss << "_temperature_" << Self::s_temperature_init << "_";
    oss << "_displace_delta_" << Self::s_displace_delta_init << "_";
    std::string prefix = oss.str();
    while(prefix.find_first_of('.') != std::string::npos)
      prefix.replace(prefix.find_first_of('.'), 1, "_dot_");
    return prefix;
  }


  template <class SampledLandscapeDS>
  inline void update_after_selection(SampledLandscapeDS& landscape, typename SampledLandscapeDS::EL_sample_rep s)
  {
    this->m_temperature = this->m_temperature_map[s];
    this->m_displace_delta = this->m_displace_delta_map[s];
  }

  template <class SampledLandscapeDS>
  inline void update_after_insertion(SampledLandscapeDS& landscape, typename SampledLandscapeDS::EL_sample_rep s)
  {
    this->m_temperature_map.insert(std::make_pair(s, this->m_temperature));
    this->m_displace_delta_map.insert(std::make_pair(s, this->m_displace_delta));
  }

  template <class SampledLandscapeDS>
  inline void update_after_acceptance_test(SampledLandscapeDS& landscape, typename SampledLandscapeDS::EL_sample_rep s)
  {
    this->m_temperature_map[s] = this->m_temperature;
    this->m_displace_delta_map[s] = this->m_displace_delta;
  }

  template <class SampledLandscapeDS>
  inline const FT& get_temperature(SampledLandscapeDS& landscape)const
  {
    return this->m_temperature;
  }
  template <class SampledLandscapeDS>
  inline void set_temperature(SampledLandscapeDS& landscape, const FT& temperature)
  {
    this->m_temperature = temperature;
  }
  template <class SampledLandscapeDS>
  inline const FT& get_displace_delta(SampledLandscapeDS& landscape)const
  {
    return this->m_displace_delta;
  }
  template <class SampledLandscapeDS>
  inline void set_displace_delta(SampledLandscapeDS& landscape, const FT& displace_delta)
  {
    this->m_displace_delta = displace_delta;
  }

};//end class T_Landscape_explorer_parameters_with_memory

//Implementation

template <class FT, class ELSampleRep>
FT T_Landscape_explorer_parameters_with_memory<FT, ELSampleRep>::s_temperature_init = 2;

template <class FT, class ELSampleRep>
FT T_Landscape_explorer_parameters_with_memory<FT, ELSampleRep>::s_displace_delta_init = 0.2;
