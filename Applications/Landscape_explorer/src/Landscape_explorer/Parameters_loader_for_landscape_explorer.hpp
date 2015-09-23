#ifndef _PARAMETERS_LOADER_FOR_LANDSCAPE_EXPLORER_
#define _PARAMETERS_LOADER_FOR_LANDSCAPE_EXPLORER_

#include <SBL/Modules/Loader_base.hpp>

#include <assert.h>
#include <vector>

template <class NumberType>
class Parameters_loader_for_TRRT;
template <class NumberType>
class Parameters_loader_for_stratified_TRRT;
template <class NumberType>
class Parameters_loader_for_BH;

template <class NumberType = double>
class Parameters_loader_for_TRRT : public SBL::Modules::Loader_base{

public:

  typedef Parameters_loader_for_TRRT<NumberType> Self;

  typedef NumberType FT;

  //! \name Attributes
  //! @{

public:

  //input

  static std::string   s_config_file_name;

  std::string          m_output_prefix;

  //goes the StopCriterion

  unsigned    m_nb_samples;

  //goes to AcceptanceTest

  FT m_lambda_Tmf;

  FT m_T;

  unsigned m_nb_fails_mode_min;

  unsigned m_nb_fails_mode_trans;

  FT m_Boltz_K;

  //goes to SampleSelector

  FT m_delta;

  std::vector<FT> m_coords;

  //goes to SampleExtender
  static std::string s_extend_mode;

  //! @}

  //! @}
  //! \name Constructors
  //! @{
    
public:

  inline Parameters_loader_for_TRRT<NumberType>(void);

  //! @}
  //! \name Accessors
  //! @{

public:
  
  inline boost::program_options::options_description add_options(void)const;

  inline std::string get_output_prefix(void)const;

  inline unsigned get_nb_samples(void)const;

  //! @}
  //! \name Modifiers
  //! @{

  inline void set_file_name(std::string& str){
    Self::s_config_file_name = str;
  }

  template<class Sample_selector>
  inline void set_params_for_the_selector(Sample_selector& selector);

  template<class Sample_extender>
  inline void set_params_for_the_extender(Sample_extender& extender);

  template<class Acceptance_test>
  inline void set_params_for_the_accept_test(Acceptance_test& accept);

  template<class Stop_criterion>
  inline void set_params_for_the_stop_criterion( Stop_criterion& stop);

  //! @}

  //! @}
  //! \name Query
  //! @{
    
public:

  inline bool check_options(std::string& message)const;

  inline std::string get_name(void)const {return "Parameters_loader_for_TRRT";}

  //! @}
  //! \name Builder
  //! @{
    
public:
  template <class Sample_selector, class Sample_extender, class Acceptance_test, class Stop_criterion>
  inline bool build(Sample_selector& selector, 
		    Sample_extender& extender, 
		    Acceptance_test& accept, 
		    Stop_criterion& stop);
  //! @}
  //! \name Loader
  //! @{
    

  bool load(unsigned verbose, std::ostream& out);

  void load_nb_samples(const std::string& str);

  void load_lambda_tmf(const std::string& str);
  //Attention: it s distance in terms of RMSD(since we multiply by sqrt(n) to get the extension in the case of  moveset and interpolation)

  void load_delta(const std::string& str);

  void load_temperature(const std::string& str);
  
  void load_nb_fails_mode_min(const std::string& str);
    
  void load_nb_fails_mode_trans(const std::string& str);
  
  void load_boltzmann_constant(const std::string& str);

  void load_init_point(std::vector<FT>& coords);

  void load_prefix(const std::string& str);

  //! @}

};

  //Implementation

template <class NumberType>
std::string Parameters_loader_for_TRRT<NumberType>::s_config_file_name = "";

template <class NumberType>
std::string Parameters_loader_for_TRRT<NumberType>::s_extend_mode = "g";

template <class NumberType>
Parameters_loader_for_TRRT<NumberType>::
  Parameters_loader_for_TRRT(void)
    : m_output_prefix(""),
      m_nb_samples(1000),
      m_lambda_Tmf(0.95),
      m_T(70), 
      m_nb_fails_mode_min(10),
      m_nb_fails_mode_trans(100),
      m_Boltz_K(3.297*pow(10, -27)),
      m_delta(0.1)
  {
  }

template <class NumberType>
  boost::program_options::options_description
  Parameters_loader_for_TRRT<NumberType>::add_options()const{
  boost::program_options::options_description options("Parameters loader for TRRT");
  options.add_options()
    ("filename,f",
     boost::program_options::value<std::string >(&Self::s_config_file_name), 
     "Input text file containing the parameters for the Landscape explorer")
    ("extend-mode,e", boost::program_options::value<std::string>(&Self::s_extend_mode), "Extend mode: interpolation vs moveset");
    return options;
  }

template <class NumberType>
template<class Sample_selector>
  void 
  Parameters_loader_for_TRRT<NumberType>::
set_params_for_the_selector(Sample_selector& selector){
    selector.init_query();
    selector.set_init_point(m_coords);
    selector.set_delta(m_delta);
  }

template <class NumberType>
  template<class Sample_extender>
  void 
  Parameters_loader_for_TRRT<NumberType>::
  set_params_for_the_extender(Sample_extender& extender){
    //set the delta of the layer of the initial point; the delta parameter will be updated at each iteration when changing the layer
    extender.set_delta(m_delta);
    extender.set_extend_mode(s_extend_mode);

  }

template <class NumberType>
template<class Acceptance_test>
void 
Parameters_loader_for_TRRT<NumberType>::
set_params_for_the_accept_test(Acceptance_test& accept){
  accept.set_kB(m_Boltz_K);
  accept.set_nb_fails_max(m_nb_fails_mode_min);
  accept.set_T_init(m_T);
  accept.set_lambda(m_lambda_Tmf);
  
}

template <class NumberType>
template<class Stop_criterion>
void 
Parameters_loader_for_TRRT<NumberType>::
set_params_for_the_stop_criterion(Stop_criterion& stop){
  stop.set_nb_samples(m_nb_samples);
}


template <class NumberType>
template<class Sample_selector, class Sample_extender, class Acceptance_test, class Stop_criterion>
bool  Parameters_loader_for_TRRT<NumberType>:: build(
					   Sample_selector& selector, 
					   Sample_extender& extender, 
					   Acceptance_test& accept, 
					   Stop_criterion& stop){
  set_params_for_the_selector(selector);
  set_params_for_the_extender(extender);
  set_params_for_the_accept_test(accept);
  set_params_for_the_stop_criterion(stop);
  return true;
}

template <class NumberType>
std::string 
Parameters_loader_for_TRRT<NumberType>::
get_output_prefix(void)const
{
  return m_output_prefix + "__TRRT";
  // to do :reimplement
  
}

template <class NumberType>
unsigned 
Parameters_loader_for_TRRT<NumberType>::get_nb_samples(void)const
{
  return m_nb_samples;
}


template <class NumberType>
bool Parameters_loader_for_TRRT<NumberType>::check_options(std::string& message)const
{
  std::ostringstream oss;
  oss << "Error: ";
  std::ifstream in(Self::s_config_file_name.c_str());
  if(!in.is_open())
    {
      oss << "Cannot open " << Self::s_config_file_name << " .";
      message = oss.str();
      return false;
    }
  in.close();
      
  if(Self::s_extend_mode.compare("g") != 0 && Self::s_extend_mode.compare("a") != 0 && Self::s_extend_mode.compare("i") != 0)
    {
      oss << "Extend mode should be g, i or a.";
      message = oss.str();
      return false;
    }
    

  return true;
}

template <class NumberType>
void Parameters_loader_for_TRRT<NumberType>::load_nb_samples(const std::string& str)
{
  std::istringstream iss(str);
  iss >> m_nb_samples;
}

template <class NumberType>
void Parameters_loader_for_TRRT<NumberType>::load_lambda_tmf(const std::string& str)
{
  std::istringstream iss(str);
  iss >> m_lambda_Tmf;
}

template <class NumberType>
void Parameters_loader_for_TRRT<NumberType>::load_delta(const std::string& str)
{
  std::istringstream iss(str);
  iss >> m_delta;
}

template <class NumberType>
void Parameters_loader_for_TRRT<NumberType>::load_temperature(const std::string& str)
{
  std::istringstream iss(str);
  iss >> m_T;
}

template <class NumberType>
void Parameters_loader_for_TRRT<NumberType>::load_nb_fails_mode_min(const std::string& str)
{
  std::istringstream iss(str);
  iss >> m_nb_fails_mode_min;
}

template <class NumberType>
void Parameters_loader_for_TRRT<NumberType>::load_nb_fails_mode_trans(const std::string& str)
{
  std::istringstream iss(str);
  iss >> m_nb_fails_mode_trans;
}

template <class NumberType>
void Parameters_loader_for_TRRT<NumberType>::load_boltzmann_constant(const std::string& str)
{
  std::istringstream iss(str);
  iss >> m_Boltz_K;
}

template <class NumberType>
void Parameters_loader_for_TRRT<NumberType>::load_prefix(const std::string& str)
{

  std::istringstream iss(str);
  iss >> m_output_prefix;
}

template <class NumberType>
bool Parameters_loader_for_TRRT<NumberType>::load(unsigned verbose, std::ostream& out)
{
  std::ifstream in(Self::s_config_file_name.c_str());

  //each line of a config file should contain two fields: the argument
  //name and its value, separated by a space character
  while(!in.eof())
    {
      std::string str1, str2;
      in >> str1;
      if(in.eof())
	continue;
      if(str1.compare("nb_samples") == 0){
	in >> str2;
	load_nb_samples(str2);
      }
      if(str1.compare("TempInit") == 0){
	in >> str2;
	load_temperature(str2);
      }
      if(str1.compare("FailsMin") == 0){
	in >> str2;
	load_nb_fails_mode_min(str2);
      }
      if(str1.compare("FailsTrans") == 0){
	in >> str2;
	load_nb_fails_mode_trans(str2);
      }
      if(str1.compare("LambdaTmf") == 0){
	in >> str2;
	load_lambda_tmf(str2);
      }
      if(str1.compare("Delta") == 0){
	in >> str2; 	
	load_delta(str2);
      }
      if(str1.compare("BoltzK") == 0){
	in >> str2;
	load_boltzmann_constant(str2);
      }
      if(str1.compare("prefix") == 0){
	in >> str2;
	load_prefix(str2);
	if(verbose)
	out <<"prefix "<<str2<<std::endl;
      }
 
      if(str1.compare("InitPoint") == 0){
	unsigned dimension;
	in >> dimension;
	FT coord;
	std::vector<FT> coords;
	for (unsigned i = 0; i < dimension; i++){
	  in >> coord;
	  m_coords.push_back(coord);
	}
	
      }
      
    }

  in.close();
  return true;
}

template <class NumberType = double>
class Parameters_loader_for_stratified_TRRT : public SBL::Modules::Loader_base{

public:
  typedef Parameters_loader_for_stratified_TRRT<NumberType> Self;
  typedef NumberType FT;

  //! \name Attributes
  //! @{
  
public:

  //input

  boost::program_options::options_description m_description;

  static std::vector<std::string>             s_config_file_names;

  std::list<Parameters_loader_for_TRRT<FT>*>  m_parameters_loaders;

  //! @}

  //! @}
  //! \name Constructors
  //! @{
    
public:

  inline Parameters_loader_for_stratified_TRRT(void);

  inline ~Parameters_loader_for_stratified_TRRT(void);

  //! @}
  //! \name Accessors
  //! @{

public:
  
  
  inline boost::program_options::options_description add_options(void)const;

  inline std::string get_output_prefix(void)const;

  inline unsigned get_nb_samples(void)const;

  //! @}

  //! @}
  //! \name Query
  //! @{
    
public:

  inline bool load(unsigned verbose, std::ostream& out)
  {
    for(unsigned i = 0; i < Self::s_config_file_names.size(); i++)
      {
	this->m_parameters_loaders.push_back(new Parameters_loader_for_TRRT<NumberType>());
	this->m_parameters_loaders.back()->set_file_name(Self::s_config_file_names[i]);
	bool b = this->m_parameters_loaders.back()->load(verbose, out);
	if(!b)
	  return false;
      }
      
    return true;
  }

  inline bool check_options(std::string& message)const
  {
    std::ostringstream oss;
    oss << "Error: ";
    for(unsigned i = 0; i < Self::s_config_file_names.size(); i++)
      {
	std::ifstream in(Self::s_config_file_names[i].c_str());
	if(!in.is_open())
	  {
	    oss << "Cannot open " << Self::s_config_file_names[i] << " .";
	    message = oss.str();
	    return false;
	  }
	in.close();
      }
  
    if(Parameters_loader_for_TRRT<FT>::s_extend_mode.compare("g") != 0 && 
       Parameters_loader_for_TRRT<FT>::s_extend_mode.compare("a") != 0 && 
       Parameters_loader_for_TRRT<FT>::s_extend_mode.compare("i") != 0)
      {
	oss << "Extend mode should be g, i or a.";
	message = oss.str();
	return false;
      }

    return true;
  }

  inline std::string get_name(void)const {return "Parameters_loader_for_stratified_TRRT";}

  //! @}
  //! \name Builder
  //! @{
    
public:

  //  template <class Sample_selector, class Sample_extender, class Acceptance_test, class Stop_criterion, class Landscape_rep >
  //  inline bool build(Sample_selector& selector,
  //                   Sample_extender& extender,
  //                   Acceptance_test& accept,
  //                   Stop_criterion& stop,
  //                   Landscape_rep& landscape);

  template <class Sample_selector, class Sample_extender, class Acceptance_test, class Stop_criterion>
  inline bool build(Sample_selector& selector, 
		    Sample_extender& extender, 
		    Acceptance_test& accept, 
		    Stop_criterion& stop);
  //! @}
  //! \name Loader
  //! @{
    
  

 //! @}

};


//Implementation

template <class NumberType>
std::vector<std::string> Parameters_loader_for_stratified_TRRT<NumberType>::s_config_file_names;

template <class NumberType>
Parameters_loader_for_stratified_TRRT<NumberType>::
Parameters_loader_for_stratified_TRRT(void)
{
}

template <class NumberType>
Parameters_loader_for_stratified_TRRT<NumberType>::
~Parameters_loader_for_stratified_TRRT(void)
{
  for(typename std::list<Parameters_loader_for_TRRT<NumberType>*>::iterator
	it = m_parameters_loaders.begin(); it != m_parameters_loaders.end(); it++)
    delete *it;
  m_parameters_loaders.clear();
}

template <class NumberType>
std::string 
Parameters_loader_for_stratified_TRRT<NumberType>::
get_output_prefix(void)const
{
  std::string prefix = "";
  for(typename std::list<Parameters_loader_for_TRRT<NumberType>*>::const_iterator
	it = m_parameters_loaders.begin(); it != m_parameters_loaders.end(); it++)
    prefix += (*it)->m_output_prefix + "__";
  return prefix + "stratified_TRRT";
  // to do :reimplement
}

template <class NumberType>
unsigned 
Parameters_loader_for_stratified_TRRT<NumberType>::get_nb_samples(void)const
{
  return m_parameters_loaders.back()->get_nb_samples();
}

template <class NumberType>
 boost::program_options::options_description
 Parameters_loader_for_stratified_TRRT<NumberType>::
 add_options(void)const{
  boost::program_options::options_description options("Parameters loader for stratified TRRT");
  options.add_options()
    ("filenames,f",
     boost::program_options::value<std::vector <std::string> >(&Self::s_config_file_names), 
     "Input text files containing the parameters for the Landscape explorer")
    ("extend-mode,e", 
     boost::program_options::value<std::string>(&Parameters_loader_for_TRRT<FT>::s_extend_mode),
     "Extend mode: interpolation vs moveset");
  return options;
 }

template <class NumberType>
template <class Sample_selector, class Sample_extender, class Acceptance_test, class Stop_criterion>
bool  Parameters_loader_for_stratified_TRRT<NumberType>::
build(Sample_selector& selector, 
      Sample_extender& extender, 
      Acceptance_test& accept, 
      Stop_criterion& stop)
{
  //for the moment we only handle 2 layers
  assert(Self::s_config_file_names.size() == 2);
  unsigned i = 0;
  for(typename std::list<Parameters_loader_for_TRRT<NumberType>*>::const_iterator
	it = m_parameters_loaders.begin(); it != m_parameters_loaders.end(); it++, i++)
    (*it)->build(selector[i], extender, accept[i], stop);
  return true;
}

template <class NumberType = double>
class Parameters_loader_for_BH  : public SBL::Modules::Loader_base{

public:

  typedef Parameters_loader_for_BH<NumberType> Self;

  typedef NumberType FT;
  //! \name Attributes
  //! @{

public:

  //input

  boost::program_options::options_description m_description;

  static std::string             s_config_file_name;
  static double       s_delta_energy_threshold;


  std::string                    m_output_prefix;

  //goes the StopCriterion

  unsigned    m_nb_samples;

  //goes to AcceptanceTest

  FT m_T;

  FT m_lambda_Tmf;

  FT m_Boltz_K;

  std::vector<FT> m_coords;

  //goes to SampleSelector

  FT m_delta;

  static std::string s_extend_mode;

  FT m_tau_Dmf;

  unsigned m_nb_fails_temp_max;

  unsigned m_nb_fails_delta_max;

  //! @}

  //! @}
  //! \name Constructors
  //! @{
    
public:

  inline Parameters_loader_for_BH(void);

  //! @}
  //! \name Accessors
  //! @{

public:
  
  inline boost::program_options::options_description add_options(void)const;

  inline std::string get_output_prefix(void)const;

  inline unsigned get_nb_samples(void)const;

  //! @}
  //! \name Modifiers
  //! @{

  inline void set_file_name(std::string& str){
    Self::s_config_file_name = str;
  }

  template<class Sample_selector>
  inline void set_params_for_the_selector(Sample_selector& selector);

  template<class Sample_extender>
  inline void set_params_for_the_extender(Sample_extender& extender);

  template<class Acceptance_test>
  inline void set_params_for_the_accept_test(Acceptance_test& accept);

  template<class Stop_criterion>
  inline void set_params_for_the_stop_criterion( Stop_criterion& stop);

  template<class Landscape_rep>
  inline void set_params_for_the_landscape_representation(Landscape_rep& landscape);
  
  
  

  //! @}

  //! @}
  //! \name Query
  //! @{
    
public:

  inline bool check_options(std::string& message)const;

  inline std::string get_name(void)const {return "Parameters_loader_for_BH";}

  //! @}
  //! \name Builder
  //! @{
    
public:
  template <class Sample_selector, class Sample_extender, class Acceptance_test, class Stop_criterion>
  inline bool build(Sample_selector& selector, 
		    Sample_extender& extender, 
		    Acceptance_test& accept, 
		    Stop_criterion& stop);
  //! @}
  //! \name Loader
  //! @{
    

  bool load(unsigned verbose, std::ostream& out);

  void load_nb_samples(const std::string& str);

  void load_lambda_tmf(const std::string& str);

  void load_delta(const std::string& str);

  void load_tau_dmf(const std::string& str);

  void load_temperature(const std::string& str);
  
  void load_nb_fails_temp_max(const std::string& str);
    
  void load_nb_fails_delta_max(const std::string& str);
  
  void load_boltzmann_constant(const std::string& str);

  void load_init_point(std::vector<FT>& coords);

  void load_prefix(const std::string& str);


};

//Implementation

template <class NumberType>
std::string Parameters_loader_for_BH<NumberType>::s_config_file_name = "";

template <class NumberType>
std::string Parameters_loader_for_BH<NumberType>::s_extend_mode = "g";

template <class NumberType>
  Parameters_loader_for_BH<NumberType>::
  Parameters_loader_for_BH(void)
    : m_output_prefix(""),
      m_nb_samples(1000),
      m_T(70), 
      m_lambda_Tmf(0.95),
      m_Boltz_K(3.297*pow(10, -27)),
      m_delta(0.1),
      m_tau_Dmf(1.01),
      m_nb_fails_temp_max(10),
      m_nb_fails_delta_max(10)
  {
  }

template <class NumberType>
boost::program_options::options_description
  Parameters_loader_for_BH<NumberType>::add_options()const{
  boost::program_options::options_description options("Parameters loader for Basin Hopping");
  options.add_options()
    ("filename,f",
     boost::program_options::value<std::string >(&Self::s_config_file_name), 
     "Input text file containing the parameters for the Landscape explorer")
    ("extend-mode,e", boost::program_options::value<std::string>(&Self::s_extend_mode), "Extend mode: interpolation vs moveset")
    ("delta-energy-threshold", boost::program_options::value<double>(&Self::s_delta_energy_threshold)->default_value(0.01), "Threshold under which two energies are compared equal");
  

  return options;
}

template <class NumberType>
  template<class Sample_selector>
  void 
  Parameters_loader_for_BH<NumberType>::
  set_params_for_the_selector(Sample_selector& selector){
    selector.set_init_point(m_coords);
  }

template <class NumberType>
  template<class Sample_extender>
  void 
  Parameters_loader_for_BH<NumberType>::
  set_params_for_the_extender(Sample_extender& extender){
    extender.set_tau_Dmf(m_tau_Dmf);
    extender.set_nb_fails_delta_max(m_nb_fails_delta_max);
    extender.set_delta(m_delta);
    extender.set_extend_mode(s_extend_mode);
    extender.set_epsilon(Self::s_delta_energy_threshold);
    typename Sample_extender::EL_sample p;
    SBL::Models::default_sample(p);
    SBL::Models::make_sample(p);
    SBL::Models::get_sample(p).set_delta_height_threshold(Self::s_delta_energy_threshold);
    SBL::Models::delete_sample(p);

  }
template <class NumberType>
template<class Acceptance_test>
void 
Parameters_loader_for_BH<NumberType>::
set_params_for_the_accept_test(Acceptance_test& accept){

  accept.set_kB(m_Boltz_K);
  accept.set_nb_fails_max(m_nb_fails_temp_max);
  accept.set_T_init(m_T);
  accept.set_lambda(m_lambda_Tmf);
  
}
template <class NumberType>
template<class Stop_criterion>
void 
Parameters_loader_for_BH<NumberType>::
set_params_for_the_stop_criterion(Stop_criterion& stop){
  stop.set_nb_samples(m_nb_samples);
}


template <class NumberType>
template<class Sample_selector, class Sample_extender, class Acceptance_test, class Stop_criterion>
bool  Parameters_loader_for_BH<NumberType>:: build(
					   Sample_selector& selector, 
					   Sample_extender& extender, 
					   Acceptance_test& accept, 
					   Stop_criterion& stop){
  set_params_for_the_selector(selector);
  set_params_for_the_extender(extender);
  set_params_for_the_accept_test(accept);
  set_params_for_the_stop_criterion(stop);
  return true;

  }
template <class NumberType>
std::string 
Parameters_loader_for_BH<NumberType>::
get_output_prefix(void)const
{
  return m_output_prefix + "__basin_hopping";
  // to do :reimplement
}

template <class NumberType>
unsigned 
Parameters_loader_for_BH<NumberType>::get_nb_samples(void)const
{
  return m_nb_samples;
}
 

template <class NumberType>
bool Parameters_loader_for_BH<NumberType>::check_options(std::string& message)const
{
  std::ostringstream oss;
  oss << "Error: ";
  std::ifstream in(Self::s_config_file_name.c_str());
  if(!in.is_open())
    {
      oss << "Cannot open " << Self::s_config_file_name << " .";
      message = oss.str();
      return false;
    }
  in.close();
      
      
  if(Self::s_extend_mode.compare("g") != 0 && Self::s_extend_mode.compare("a") != 0 && Self::s_extend_mode.compare("i") != 0)
    {
      oss << "Extend mode should be g, i or a.";
      message = oss.str();
      return false;
    }

  return true;
}

template <class NumberType>
void Parameters_loader_for_BH<NumberType>::load_nb_samples(const std::string& str)
{
  std::istringstream iss(str);
  iss >> m_nb_samples;
}

template <class NumberType>
void Parameters_loader_for_BH<NumberType>::load_lambda_tmf(const std::string& str)
{
  std::istringstream iss(str);
  iss >> m_lambda_Tmf;
}

template <class NumberType>
void Parameters_loader_for_BH<NumberType>::load_delta(const std::string& str)
{
  std::istringstream iss(str);
  iss >> m_delta;
}

template <class NumberType>
void Parameters_loader_for_BH<NumberType>::load_tau_dmf(const std::string& str)
{
  std::istringstream iss(str);
  iss >> m_tau_Dmf;
}

template <class NumberType>
void Parameters_loader_for_BH<NumberType>::load_temperature(const std::string& str)
{
  std::istringstream iss(str);
  iss >> m_T;
}

template <class NumberType>
void Parameters_loader_for_BH<NumberType>::load_nb_fails_temp_max(const std::string& str)
{
  std::istringstream iss(str);
  iss >> m_nb_fails_temp_max;
}

template <class NumberType>
void Parameters_loader_for_BH<NumberType>::load_nb_fails_delta_max(const std::string& str)
{
  std::istringstream iss(str);
  iss >> m_nb_fails_delta_max;
}

template <class NumberType>
void Parameters_loader_for_BH<NumberType>::load_boltzmann_constant(const std::string& str)
{
  std::istringstream iss(str);
  iss >> m_Boltz_K;
}

template <class NumberType>
void Parameters_loader_for_BH<NumberType>::load_prefix(const std::string& str)
{

  std::istringstream iss(str);
  iss >> m_output_prefix;
  
}

template <class NumberType>
bool Parameters_loader_for_BH<NumberType>::load(unsigned verbose, std::ostream& out)
{
  std::ifstream in(Self::s_config_file_name.c_str());

  //each line of a config file should contain two fields: the argument
  //name and its value, separated by a space character
  while(!in.eof())
    {
      std::string str1, str2;
      in >> str1;
      if(in.eof())
	continue;
      if(str1.compare("nb_samples") == 0){
	in >> str2;
	load_nb_samples(str2);
      }
      if(str1.compare("TempInit") == 0){
	in >> str2;
	load_temperature(str2);
      }
      if(str1.compare("FailsTemp") == 0){
	in >> str2;
	load_nb_fails_temp_max(str2);
      }
      if(str1.compare("FailsDelta") == 0){
	in >> str2;
	load_nb_fails_delta_max(str2);
      }
      if(str1.compare("LambdaTmf") == 0){
	in >> str2;
	load_lambda_tmf(str2);
      }
      if(str1.compare("Delta") == 0){
	in >> str2; 	
	load_delta(str2);
      }
      if(str1.compare("TauDmf") == 0){
	in >> str2;
	load_tau_dmf(str2);
      }
      if(str1.compare("BoltzK") == 0){
	in >> str2;
	load_boltzmann_constant(str2);
      }
      if(str1.compare("prefix") == 0){
	in >> str2;
	load_prefix(str2);
	if(verbose)
	  out <<"prefix "<<str2<<std::endl;
      }
 
      if(str1.compare("InitPoint") == 0){
	unsigned dimension;
	in >> dimension;
	FT coord;
	std::vector<FT> coords;
	for (unsigned i = 0; i < dimension; i++){
	  in >> coord;
	  m_coords.push_back(coord);
	}
	
      }
      
    }

  in.close();
  return true;
}
template <class NumberType>
double Parameters_loader_for_BH<NumberType>::s_delta_energy_threshold = 0.01;
#endif
