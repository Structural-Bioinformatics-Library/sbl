#ifndef _LANDSCAPE_EXPLORER_PARAMETERS_HPP_
#define _LANDSCAPE_EXPLORER_PARAMETERS_HPP_

#include <CGAL/Cartesian.h>
#include <SBL/Models/BLN_conformation.hpp>
#include <SBL/Models/Elevated_sample.hpp>
#include <SBL/Models/Sample_manipulators.hpp>
#include <SBL/Modules/Module_based_workflow.hpp>
#include <boost/serialization/nvp.hpp>

//List of classes
template <class FT, class Distance>
class T_Landscape_explorer_parameters_default;
template <class FT, class Distance>
class T_Landscape_explorer_parameters_with_layers;
template <class LandscapeExplorerParametersBase>
class T_Landscape_explorer_parameters_with_reinit;
template <class LandscapeExplorerParametersBase, class ELSampleRep>
class T_Landscape_explorer_parameters_with_memory;
template <class LandscapeExplorerParametersBase, class ELSampleType, class ELSampleRep>
class T_Landscape_explorer_parameters_with_sample_map;

template <class NumberType, class Distance>
class T_Landscape_explorer_parameters_default : public SBL::IO::Loader_base
{

public:

  typedef NumberType                                            FT;

  typedef T_Landscape_explorer_parameters_default<FT, Distance> Self;

  typedef SBL::IO::Loader_base                                  Base;

  class Is_lower_sample
  {
  public:
    inline bool operator()(const typename Distance::Point& p, const typename Distance::Point& q)const
    {
      return Self::is_lower(p, q);
    }
  };
  
private:

  static FT     s_temperature_init;

  static FT     s_lambda_Tmf;

  static FT     s_displace_delta_init;

  static FT     s_tau_Dmf;

  static FT     s_height_epsilon;

  static FT     s_distance_epsilon;

  static Distance s_distance;
  
  std::list<FT>   m_temperatures;

  std::list<FT>   m_displace_deltas;
  
public:

  inline boost::program_options::options_description add_options(void)const
  {
      boost::program_options::options_description options("Landscape Explorer Parameters");

      options.add_options()
	("temperature", boost::program_options::value<FT>(&Self::s_temperature_init)->default_value(2), "Initial temperature to start with.")
	("lambda-Tmf", boost::program_options::value<FT>(&Self::s_lambda_Tmf)->default_value(0.95), "Multiplicative factor for adjusting the temperature.")
	("displace-delta", boost::program_options::value<FT>(&Self::s_displace_delta_init)->default_value(0.2), "Radius of the sphere from which a sample is extended.")
	("tau-Dmf", boost::program_options::value<FT>(&Self::s_tau_Dmf)->default_value(0.95), "Multiplicative factor when changing the dispalce delta.")
	("height-epsilon", boost::program_options::value<FT>(&Self::s_height_epsilon)->default_value(0.01), "Epsilon value on the height under which two samples are considered to be identical.")
	("distance-epsilon", boost::program_options::value<FT>(&Self::s_distance_epsilon)->default_value(0), "Second epsilon value on the distance under which two samples are considered to be identical (if not positive, not used).");

      return options;
  }

  inline bool load(unsigned verbose, std::ostream& out)
  {
    this->m_temperatures.push_back(Self::s_temperature_init);
    this->m_displace_deltas.push_back(Self::s_displace_delta_init);
    return true;
  }

  inline bool check_options(std::string& message)const
  {
    std::ostringstream oss;
    if(Self::s_lambda_Tmf <= 0 || Self::s_lambda_Tmf > 1)
      {
	oss << "Error: lambda Tmf should be in (0, 1] but is " << Self::s_lambda_Tmf << std::endl;
	return false;
      }
    if(Self::s_tau_Dmf <= 0 || Self::s_tau_Dmf > 1)
      {
	oss << "Error: tau Dmf should be in (0, 1] but is set to " << Self::s_tau_Dmf << " !";
	message = oss.str();
	return false;
      }
    if(Self::s_displace_delta_init <= 0)
      {
	oss << "Error: displace delta should be strictely positive but is " << Self::s_displace_delta_init << std::endl;
	return false;
      }
    if(Self::s_height_epsilon <= 0)
      {
	oss << "Error: Epsilon value should be strictely positive but is set to " << Self::s_height_epsilon << " !";
	message = oss.str();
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
    oss << "_temp_" << Self::s_temperature_init << "_";
    if(Self::s_lambda_Tmf != 0.95)
      oss << "_lambda_Tmf_" << Self::s_lambda_Tmf << "_";
    oss << "_delta_" << Self::s_displace_delta_init << "_";
    if(Self::s_tau_Dmf != 0.95)
      oss << "_tau_Dmf_" << Self::s_tau_Dmf << "_";
    oss << "_epsh_" << Self::s_height_epsilon << "_";
    if(Self::s_distance_epsilon > 0)
      oss << "_epsd_" << Self::s_distance_epsilon << "_";                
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
    landscape.get_selector().update(landscape, s);
  }

  template <class SampledLandscapeDS>
  inline void update_after_acceptance_test(SampledLandscapeDS& landscape, typename SampledLandscapeDS::EL_sample_rep s)
  {
    //no update
  }

  static inline bool is_lower(const typename Distance::Point& p, const typename Distance::Point& q)
  {
    return p->get_height() + Self::s_height_epsilon < q->get_height();
  }        

  static inline bool are_identical(const typename Distance::Point& p, const typename Distance::Point& q)
  {
    if(CGAL::abs(q->get_height() - p->get_height()) >= Self::s_height_epsilon)
      return false;

    if(Self::s_distance_epsilon <= 0)
      return true;
    else
      return Self::s_distance(p, q) < Self::s_distance_epsilon;
  }
  
  template <class SampledLandscapeDS>
  inline const FT& get_initial_temperature(SampledLandscapeDS& landscape)const
  {
    return Self::s_temperature_init;
  }
  template <class SampledLandscapeDS>
  inline const FT& get_initial_displace_delta(SampledLandscapeDS& landscape)const
  {
    return Self::s_displace_delta_init;
  }                               
  
  template <class SampledLandscapeDS>
  inline const FT& get_temperature(SampledLandscapeDS& landscape)const
  {
    return this->m_temperatures.back();
  }
  template <class SampledLandscapeDS>
  inline void set_temperature(SampledLandscapeDS& landscape, const FT& temperature)
  {
    if(this->m_temperatures.back() != temperature)
      this->m_temperatures.push_back(temperature);
  }
  template <class SampledLandscapeDS>
  inline const FT& get_lambda_Tmf(SampledLandscapeDS& landscape)const
  {
    return Self::s_lambda_Tmf;
  }
  template <class SampledLandscapeDS>
  inline const FT& get_displace_delta(SampledLandscapeDS& landscape)const
  {
    return this->m_displace_deltas.back();
  }
  template <class SampledLandscapeDS>
  inline void set_displace_delta(SampledLandscapeDS& landscape, const FT& displace_delta)
  {
    if(this->m_displace_deltas.back() != displace_delta)
      this->m_displace_deltas.push_back(displace_delta);
  }
  template <class SampledLandscapeDS>
  inline const FT& get_tau_Dmf(SampledLandscapeDS& landscape)const
  {
    return Self::s_tau_Dmf;
  }
  template <class SampledLandscapeDS>
  inline const FT& get_epsilon_height(SampledLandscapeDS& landscape)const
  {
    return Self::s_height_epsilon;
  }
  template <class SampledLandscapeDS>
  inline const FT& get_epsilon_distance(SampledLandscapeDS& landscape)const
  {
    return Self::s_distance_epsilon;
  }

  friend class boost::serialization::access;

  template <class Archive>
  inline void serialize(Archive& ar, const unsigned BOOST_PFTO int version)
  {
    ar & boost::serialization::make_nvp("temperatures", this->m_temperatures);
    ar & boost::serialization::make_nvp("displace_deltas", this->m_displace_deltas);  
  }                   
  
};//end class T_Landscape_explorer_parameters_default

//Implementation

template <class FT, class Distance>
FT T_Landscape_explorer_parameters_default<FT, Distance>::s_temperature_init = 2;

template <class FT, class Distance>
FT T_Landscape_explorer_parameters_default<FT, Distance>::s_lambda_Tmf = 0.95;

template <class FT, class Distance>
FT T_Landscape_explorer_parameters_default<FT, Distance>::s_displace_delta_init = 0.2;
    
template <class FT, class Distance>
FT T_Landscape_explorer_parameters_default<FT, Distance>::s_tau_Dmf = 0.95;

template <class FT, class Distance>
FT T_Landscape_explorer_parameters_default<FT, Distance>::s_height_epsilon = 0.01;

template <class FT, class Distance>
FT T_Landscape_explorer_parameters_default<FT, Distance>::s_distance_epsilon = 0;

template <class FT, class Distance>
Distance T_Landscape_explorer_parameters_default<FT, Distance>::s_distance;

template <class NumberType, class Distance>
class T_Landscape_explorer_parameters_with_layers : public SBL::IO::Loader_base
{

public:

  typedef NumberType                                            FT;

  typedef T_Landscape_explorer_parameters_with_layers<FT, Distance> Self;

  typedef SBL::IO::Loader_base                                  Base;

    class Is_lower_sample
    {
    public:
      inline bool operator()(const typename Distance::Point& p, const typename Distance::Point& q)const
      {
	return Self::is_lower(p, q);
      }
    };

private:

  static unsigned            s_nb_layers;

  static std::vector<FT>     s_temperature_inits;

  static std::vector<FT>     s_displace_delta_inits;

  static std::vector<FT>     s_height_epsilons;

  static std::vector<FT>     s_distance_epsilons;

  static Distance s_distance;

  std::vector<FT>            m_temperatures;

  std::vector<FT>            m_displace_deltas;

public:

  inline boost::program_options::options_description add_options(void)const
  {
    boost::program_options::options_description options("Landscape Explorer Parameters");

    options.add_options()
      ("nb-layers", boost::program_options::value<unsigned>(&Self::s_nb_layers)->default_value(2), "Number of layers.")
      ("temperature", boost::program_options::value<std::vector<FT> >(&Self::s_temperature_inits), "Initial temperatures to start with.")
      ("displace-delta", boost::program_options::value<std::vector<FT> >(&Self::s_displace_delta_inits), "Radii of the sphere from which a sample is extended.")
      ("height-epsilon", boost::program_options::value<std::vector<FT> >(&Self::s_height_epsilons), "Epsilon values on the height under which two samples are considered to be identical.")
      ("distance-epsilon", boost::program_options::value<std::vector<FT> >(&Self::s_distance_epsilons), "Second epsilons value on the distance under which two samples are considered to be identical.");

    return options;
  }

  inline bool load(unsigned verbose, std::ostream& out)
  {
    FT init = Self::s_temperature_inits.back();
    while(Self::s_temperature_inits.size() < Self::s_nb_layers)
      Self::s_temperature_inits.push_back(init);
    init = Self::s_displace_delta_inits.back();
    while(Self::s_displace_delta_inits.size() < Self::s_nb_layers)
      Self::s_displace_delt_inits.push_back(init);
    init = Self::s_height_epsilons.back();
    while(Self::s_height_epsilons.size() < Self::s_nb_layers)
      Self::s_height_epsilons.push_back(init);
    init = Self::s_distance_epsilons.back();
    while(Self::s_distance_epsilons.size() < Self::s_nb_layers)
      Self::s_distance_epsilons.push_back(init);
    
    for(unsigned i = 0; i < Self::s_nb_layers; i++)
      {
	this->m_temperatures.push_back(Self::s_temperature_inits[i]);
	this->m_displace_deltas.push_back(Self::s_displace_delta_inits[i]);
      }
    return true;
  }

  inline bool check_options(std::string& message)const
  {
    std::ostringstream oss;

    if(Self::s_nb_layers < 2)
      {
	oss << "Error: at least 2 layers are required." << std::endl;
	return false;
      }           
    if(Self::s_temperature_inits.empty() || Self::s_temperature_inits.size() > Self::s_nb_layers)
      {
	oss << "Error: at least 1 but less than " << Self::s_nb_layers << " displace delta should be specified." << std::endl;
	return false;
      }               
    if(Self::s_displace_delta_inits.empty() || Self::s_displace_delta_inits.size() > Self::s_nb_layers)
      {
	oss << "Error: at least 1 but less than " << Self::s_nb_layers << " displace delta should be specified." << std::endl;
	return false;
      }
    if(Self::s_height_epsilons.empty() || Self::s_height_epsilons.size() > Self::s_nb_layers)
      {
	oss << "Error: at least 1 but less than " << Self::s_nb_layers << " displace delta should be specified." << std::endl;
	return false;
      }

    if(Self::s_distance_epsilons.empty() || Self::s_distance_epsilons.size() > Self::s_nb_layers)
      {
	oss << "Error: at least 1 but less than " << Self::s_nb_layers << " displace delta should be specified." << std::endl;
	return false;
      }
    
    for(unsigned i = 0; i < Self::s_displace_delta_inits.size(); i++)
      if(Self::s_displace_delta_inits[i] <= 0)
	{
	  oss << "Error: " << i << "th displace delta should be strictely positive but is " << Self::s_displace_delta_init << std::endl;
	  return false;
	}
    for(unsigned i = 0; i < Self::s_height_epsilons.size(); i++)
    if(Self::s_height_epsilons[i] <= 0)
      {
	oss << "Error: " << i << "th epsilon value should be strictely positive but is set to " << Self::s_height_epsilon << " !";
        message = oss.str();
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
    for(unsigned i = 0; i < Self::s_temperature_inits.size(); i++)
      oss << "_temp_" << Self::s_temperature_inits[i] << "_";
    for(unsigned i = 0; i < Self::s_displace_delta_inits.size(); i++)
      oss << "_delta_" << Self::s_displace_delta_inits[i] << "_";
    for(unsigned i = 0; i < Self::s_height_epsilons.size(); i++)
      oss << "_epsh_" << Self::s_height_epsilons[i] << "_";
    for(unsigned i = 0; i < Self::s_distance_espilons.size(); i++)
      if(Self::s_distance_epsilons[i] > 0)
	oss << "_epsd_" << Self::s_distance_epsilons[i] << "_";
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
    landscape.get_selector().update(landscape, s);
  }

  template <class SampledLandscapeDS>
  inline void update_after_acceptance_test(SampledLandscapeDS& landscape, typename SampledLandscapeDS::EL_sample_rep s)
  {
    //no update
  }
  static inline bool is_lower(const typename Distance::Point& p, const typename Distance::Point& q)
  {
    return p->get_height() + Self::s_height_epsilons[0] < q->get_height();
  }
  static inline bool are_identical(const typename Distance::Point& p, const typename Distance::Point& q)
  {
    if(CGAL::abs(q->get_height() - p->get_height()) >= Self::s_height_epsilons[0])
      return false;

    if(Self::s_distance_epsilons[0] <= 0)
      return true;
    else
      return Self::s_distance(p, q) < Self::s_height_epsilons[0];
  }

  template <class SampledLandscapeDS>
  inline const FT& get_initial_temperature(SampledLandscapeDS& landscape)const
  {
    return Self::s_temperature_inits[landscape.get_current_layer()];
  }
  template <class SampledLandscapeDS>
  inline const FT& get_initial_displace_delta(SampledLandscapeDS& landscape)const
  {
    return Self::s_displace_delta_inits[landscape.get_current_layer()];
  }
  template <class SampledLandscapeDS>
  inline const FT& get_temperature(SampledLandscapeDS& landscape)const
  {
    return this->m_temperatures[landscape.get_current_layer()];
  }
  template <class SampledLandscapeDS>
  inline void set_temperature(SampledLandscapeDS& landscape, const FT& temperature)
  {
    this->m_temperatures[landscape.get_current_layer()] = temperature;
  }
  template <class SampledLandscapeDS>
  inline const FT& get_displace_delta(SampledLandscapeDS& landscape)const
  {
    return this->m_displace_deltas[landscape.get_current_layer()];
  }
  template <class SampledLandscapeDS>
  inline void set_displace_delta(SampledLandscapeDS& landscape, const FT& displace_delta)
  {
    this->m_displace_deltas[landscape.get_current_layer()] = displace_delta;
  }
  template <class SampledLandscapeDS>
  inline const FT& get_epsilon_height(SampledLandscapeDS& landscape)const
  {
    return Self::s_height_epsilons[landscape.get_current_layer()];
  }
  template <class SampledLandscapeDS>
  inline const FT& get_epsilon_distance(SampledLandscapeDS& landscape)const
  {
    return Self::s_distance_epsilons[landscape.get_current_layer()];
  }

};//end class T_Landscape_explorer_parameters_with_layers

//Implementation

template <class FT, class Distance>
unsigned T_Landscape_explorer_parameters_with_layers<FT, Distance>::s_nb_layers;

template <class FT, class Distance>
std::vector<FT> T_Landscape_explorer_parameters_with_layers<FT, Distance>::s_temperature_inits;

template <class FT, class Distance>
std::vector<FT> T_Landscape_explorer_parameters_with_layers<FT, Distance>::s_displace_delta_inits;

template <class FT, class Distance>
std::vector<FT> T_Landscape_explorer_parameters_with_layers<FT, Distance>::s_height_epsilons;

template <class FT, class Distance>
std::vector<FT> T_Landscape_explorer_parameters_with_layers<FT, Distance>::s_distance_epsilons;

template <class FT, class Distance>
Distance T_Landscape_explorer_parameters_with_layers<FT, Distance>::s_distance;


template <class LandscapeExplorerParametersBase>
class T_Landscape_explorer_parameters_with_reinit : public LandscapeExplorerParametersBase
{

public:

  typedef T_Landscape_explorer_parameters_with_reinit<LandscapeExplorerParametersBase> Self;

  typedef LandscapeExplorerParametersBase     Base;
  
private:

  static unsigned s_reinit_number;

public:

  inline boost::program_options::options_description add_options(void)const
  {
    boost::program_options::options_description options = Base::add_options();

    options.add_options()
      ("reinit-number", boost::program_options::value<unsigned>(&Self::s_reinit_number)->default_value(0), "Reinitialize all the parameters to their initial value each N samples (0 means never).");

    return options;
  }

  inline std::string get_output_prefix(void)const
  {
    std::string prefix = Base::get_output_prefix();
    std::ostringstream oss;
    if(Self::s_reinit_number > 0)
      oss << "_reinit_number_" << Self::s_reinit_number << "_";
    prefix += oss.str();
    while(prefix.find_first_of('.') != std::string::npos)
      prefix.replace(prefix.find_first_of('.'), 1, "_dot_");
    return prefix;
  }

  template <class SampledLandscapeDS>
  inline void update_after_insertion(SampledLandscapeDS& landscape, typename SampledLandscapeDS::EL_sample_rep s)
  {
    Base::update_after_insertion(landscape, s);
    if(Self::s_reinit_number > 0 && landscape.get_number_of_samples() > 0 && landscape.get_number_of_samples() % Self::s_reinit_number == 0)
      {
	Base::set_temperature(landscape, Base::get_initial_temperature(landscape));
	Base::set_displace_delta(landscape, Base::get_initial_displace_delta(landscape));
      }
  }

};//end class T_Landscape_explorer_parameters_with_reinit

//Implementation

template <class LandscapeExplorerParametersBase>
unsigned T_Landscape_explorer_parameters_with_reinit<LandscapeExplorerParametersBase>::s_reinit_number = 0;

template <class LandscapeExplorerParametersBase, class ELSampleRep>
class T_Landscape_explorer_parameters_with_memory : public LandscapeExplorerParametersBase
{

public:

  typedef T_Landscape_explorer_parameters_with_memory<LandscapeExplorerParametersBase, ELSampleRep> Self;

  typedef LandscapeExplorerParametersBase                  Base;

  typedef std::map<ELSampleRep, typename Base::FT>                   Sample_to_value_map;
  
private:

  Sample_to_value_map m_temperature_map;

  Sample_to_value_map m_displace_delta_map;
  
public:

  template <class SampledLandscapeDS>
  inline void update_after_selection(SampledLandscapeDS& landscape, typename SampledLandscapeDS::EL_sample_rep s)
  {
    Base::update_after_selection(landscape, s);
    Base::set_temperature(landscape, this->m_temperature_map[s]);
    Base::set_displace_delta(landscape, this->m_displace_delta_map[s]);
  }

  template <class SampledLandscapeDS>
  inline void update_after_insertion(SampledLandscapeDS& landscape, typename SampledLandscapeDS::EL_sample_rep s)
  {
    Base::update_after_insertion(landscape, s);
    this->m_temperature_map.insert(std::make_pair(s, Base::get_temperature(landscape)));
    this->m_displace_delta_map.insert(std::make_pair(s, Base::get_displace_delta(landscape)));
  }

  template <class SampledLandscapeDS>
  inline void update_after_acceptance_test(SampledLandscapeDS& landscape, typename SampledLandscapeDS::EL_sample_rep s)
  {
    Base::update_after_acceptance_test(landscape, s);
    this->m_temperature_map[s] = Base::get_temperature(landscape);
    this->m_displace_delta_map[s] = Base::get_displace_delta(landscape);
  }

};//end class T_Landscape_explorer_parameters_with_memory


template <class LandscapeExplorerParametersBase, class ELSampleType, class ELSampleRep>
class T_Landscape_explorer_parameters_with_sample_map : public LandscapeExplorerParametersBase
{

public:

  typedef T_Landscape_explorer_parameters_with_sample_map<LandscapeExplorerParametersBase, ELSampleType, ELSampleRep> Self;

  typedef LandscapeExplorerParametersBase Base;

  typedef std::map<ELSampleType*, ELSampleRep, typename Base::Is_lower_sample>                EL_sample_type_to_rep_map;

private:

  EL_sample_type_to_rep_map m_type_to_rep_map;
  
public:

  inline ELSampleRep get_sample_rep(ELSampleType* s)
  {
    return this->m_type_to_rep_map[s];
  }
  
  template <class SampledLandscapeDS>
  inline void update_after_insertion(SampledLandscapeDS& landscape, typename SampledLandscapeDS::EL_sample_rep s)
  {
    Base::update_after_insertion(landscape, s);
    this->m_type_to_rep_map.insert(std::make_pair(landscape.get_sample(s), s));
  }

};

#endif
