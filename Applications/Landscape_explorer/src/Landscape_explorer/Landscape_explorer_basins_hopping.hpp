#ifndef _LANDSCAPE_EXPLORER_BASINS_HOPPING_HPP_
#define _LANDSCAPE_EXPLORER_BASINS_HOPPING_HPP_

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif


#ifndef _BOOST_FILESYSTEM_HPP_
#define _BOOST_FILESYSTEM_HPP_
#include <boost/filesystem.hpp>
#endif

//List of classes
template <class ELSampleType, class SampleSelector, class SampleExtender>
class T_Landscape_explorer_basins_hopping;
template <class ELSampleType, class SampleRandomGenerator>
class T_Sample_selector_for_BH;
template <class SampleSelectorBH, class SampleSelectorHybridizer>
class T_Sample_selector_hybrid_for_BH;
template <class ELSampleType, class Quencher>
class T_Sample_extender_for_BH;


template <class ELSampleType, class SampleSelector, class SampleExtender>
class T_Landscape_explorer_basins_hopping
{
public:

  typedef T_Landscape_explorer_basins_hopping<ELSampleType, SampleSelector, SampleExtender> Self;

  typedef SampleSelector                                              Sample_selector;

  typedef SampleExtender                                              Sample_extender;

  typedef ELSampleType                                                EL_sample_type;

  typedef typename ELSampleType::FT                                   FT;

  typedef std::vector<EL_sample_type*>                                Samples_container;

  typedef unsigned                                                    EL_sample_rep;

private:
  
  Samples_container m_samples;

  bool              m_has_selection;
  
  EL_sample_rep     m_selection;

  Sample_selector   m_sample_selector;

  Sample_extender   m_sample_extender;
  
public:
  
  inline T_Landscape_explorer_basins_hopping(void)
    : m_has_selection(false)
  {
  }

  inline Sample_selector& get_selector(void)
  {
    return this->m_sample_selector;
  }

  inline EL_sample_type* get_last_generated_sample(void)
  {
    return this->m_sample_selector.get_last_generated_sample();
  }

  inline EL_sample_rep get_selection(void)const
  {
    return this->m_selection;
  }

  inline void set_selection(EL_sample_rep s)
  {
    this->m_has_selection = true;
    this->m_selection = s;
  }

  inline Sample_extender& get_extender(void)
  {
    return this->m_sample_extender;
  }       

  inline unsigned get_number_of_samples(void)const
  {
    return this->m_samples.size();
  }
  inline EL_sample_rep get_last_sample(void)const
  {
    return this->m_samples.size() - 1;
  }
  inline EL_sample_type* get_last_minimum(void)
  {
    return this->get_sample(this->get_last_sample());
  }                
  inline EL_sample_type* get_sample(EL_sample_rep s)
  {
    return this->m_samples[s];
  }
  inline unsigned get_number_of_connected_components(void)const
  {
    return 1;
  }

  template <class Parameters>
  inline void insert(Parameters& parameters, EL_sample_type* s)
  {
    this->m_samples.push_back(s);
    parameters.update_after_insertion(*this, this->get_last_sample());
  }

  template <class OutputIterator>
  inline OutputIterator get_samples(OutputIterator out)const
  {
    return out;
  }

  template <class OutputIterator>
  inline OutputIterator get_minima(OutputIterator out)const
  {
    return std::copy(this->m_samples.begin(), this->m_samples.end(), out);
  }

};

template <class ELSampleType, class SampleRandomGenerator>
class T_Sample_selector_for_BH
{
public:
  
  typedef T_Sample_selector_for_BH<ELSampleType, SampleRandomGenerator> Self;

  typedef ELSampleType EL_sample_type;
  
private:
  
  static std::string s_init_filename;
  
  SampleRandomGenerator m_generator;
  
public:

  template <class LandscapeExplorer>
  void update(LandscapeExplorer& landscape, typename LandscapeExplorer::EL_sample_rep s)
  {
  }
    
  void add_options(boost::program_options::options_description& options)const
  {
    options.add_options()
      ("init-sample", boost::program_options::value<std::string>(&Self::s_init_filename), "File listing one initial sample.");
  }
  
  bool check_options(std::string& message)const
  {
    std::ostringstream oss;
    if(Self::s_init_filename.compare("") != 0)
      {
	try
	  {
	    std::ifstream in(Self::s_init_filename.c_str());
	    in.close();
	  }
	catch(std::exception e)
	  {
	    std::ostringstream oss;
	    oss << "Error: cannot open this init file with a sample: " << Self::s_init_filename;
	    return false;	  
	  }
      }
    
    return true;
  }
  
  std::string get_output_prefix(void)const
  {
    std::ostringstream oss;
    oss << "_init_file_" << boost::filesystem::path(Self::s_init_filename).stem().string() << "_";

    std::string prefix = oss.str();
    while(prefix.find_first_of('.') != std::string::npos)
      prefix.replace(prefix.find_first_of('.'), 1, "_dot_");
    
    return prefix;
  }
  
  template <class LandscapeExplorer, class ExplorerParameters>
  typename LandscapeExplorer::EL_sample_rep operator()(LandscapeExplorer& landscape, ExplorerParameters& parameters)
  {
      if(landscape.get_number_of_samples() == 0)
	{
	  if(Self::s_init_filename.compare("") != 0)
	    this->load_init_point(landscape, parameters);
	  else
	    {
	      ELSampleType* g = new ELSampleType(this->m_generator());
	      g->set_height();
	      landscape.insert(parameters, g);
	    }
	}

      landscape.set_selection(landscape.get_last_sample());
      return landscape.get_last_sample();
    }


    //requirement but no last generated: return NULL
    inline ELSampleType* get_last_generated_sample(void)
    {
      return NULL;
    }                                   
    
  private:
    
  template <class LandscapeExplorer, class ExplorerParameters>
  void load_init_point(LandscapeExplorer& landscape, ExplorerParameters& parameters)const
  {
    std::ifstream in(Self::s_init_filename.c_str());
    ELSampleType* s = new ELSampleType();
    in >> *s;
    in.close();
    s->set_height();
    landscape.insert(parameters, s);
  }
};

template <class ELSampleType, class SampleRandomGenerator>
std::string T_Sample_selector_for_BH<ELSampleType, SampleRandomGenerator>::s_init_filename = "";

template <class SampleSelectorBH, class SampleSelectorHybridizer>
class T_Sample_selector_hybrid_for_BH
{
public:
  
  typedef T_Sample_selector_hybrid_for_BH<SampleSelectorBH, SampleSelectorHybridizer> Self;
  
  enum Selector_hybrid_mode
    {
      SELECTOR_MAIN,
      SELECTOR_HYBRID
    };           
  
private:
  
  static Selector_hybrid_mode s_selector_hybrid_mode;
  
  static std::string   s_init_filename;  
  
  static unsigned      s_nb_main_selector;
  
  static unsigned      s_nb_hybrid_selector;  
  
  unsigned             m_nb_selection;
  
  SampleSelectorBH m_main_selector;
  
  SampleSelectorHybridizer m_hybrid_selector;
  
public:
  
  inline T_Sample_selector_hybrid_for_BH(void)
    : m_nb_selection(0),
      m_main_selector(),
      m_hybrid_selector()
  {
  }

  template <class LandscapeExplorer>
  void update(LandscapeExplorer& landscape, typename LandscapeExplorer::EL_sample_rep s)
  {
    this->m_main_selector.update(landscape, s);
    this->m_hybrid_selector.update(landscape, s);
  }
  
  void add_options(boost::program_options::options_description& options)const
  {
    options.add_options()
      ("init-sample", boost::program_options::value<std::string>(&Self::s_init_filename), "File listing the initial samples.")
      ("nb-main-selector", boost::program_options::value<unsigned>(&Self::s_nb_main_selector)->default_value(100), "Number of consecutive selections with the main selector.")
      ("nb-hybrid-selector", boost::program_options::value<unsigned>(&Self::s_nb_hybrid_selector)->default_value(1), "Number of consecutive selections with the hybrid selector.");
  }
  
  bool check_options(std::string& message)const
  {
    std::ostringstream oss;
    if(Self::s_nb_main_selector == 0)
      {
	oss << "Error: Number of consecutive selections of main selector cannot be 0 !";
	message = oss.str();
	return false;
      }
    if(Self::s_nb_hybrid_selector == 0)
      {
	oss << "Error: Number of consecutive selections of hybrid selector cannot be 0 !";
	message = oss.str();
	return false;
      }                    
    if(Self::s_init_filename.compare("") != 0)
      {
	try
	  {
	    std::ifstream in(Self::s_init_filename.c_str());
	    in.close();
	  }
	catch(std::exception e)
	  {
	    std::ostringstream oss;
	    oss << "Error: cannot open this init file with a sample: " << Self::s_init_filename;
	    return false;
	  }
      }

      return true;
    }

    std::string get_output_prefix(void)const
    {
      std::ostringstream oss;
      oss << "_init_file_" << boost::filesystem::path(Self::s_init_filename).stem().string() << "_";
      oss << "_main_select_" << Self::s_nb_main_selector << "_";
      if(Self::s_nb_hybrid_selector > 1)
	oss << "_hybrid_select_" << Self::s_nb_hybrid_selector << "_";

      std::string prefix = oss.str();
      while(prefix.find_first_of('.') != std::string::npos)
	prefix.replace(prefix.find_first_of('.'), 1, "_dot_");

      return prefix;
    }             

  template <class LandscapeExplorer, class ExplorerParameters>
  typename LandscapeExplorer::EL_sample_rep operator()(LandscapeExplorer& landscape, ExplorerParameters& parameters)
  {
    typename LandscapeExplorer::EL_sample_rep s;

    if(landscape.get_number_of_samples() == 0)
      {
	//if no file provided, the other selectors manage this case
	if(Self::s_init_filename.compare("") != 0)
	  this->load_init_point(landscape, parameters);
      }
      
    switch(Self::s_selector_hybrid_mode)
      {
      case SELECTOR_MAIN   : s = this->m_main_selector(landscape, parameters); break;
      case SELECTOR_HYBRID : s = this->m_hybrid_selector(landscape, parameters); break;
      }
    this->m_nb_selection++;
    switch(Self::s_selector_hybrid_mode)
      {
      case SELECTOR_MAIN   :
	if(Self::s_nb_main_selector == this->m_nb_selection)
	  {
	    this->m_nb_selection = 0;
	    Self::s_selector_hybrid_mode = SELECTOR_HYBRID;
	  }
	break;
      case SELECTOR_HYBRID :
	if(Self::s_nb_hybrid_selector == this->m_nb_selection)
	  {
	    this->m_nb_selection = 0;
	    Self::s_selector_hybrid_mode = SELECTOR_MAIN;
	  }
	break;                  
      }                   
    
    return s;
  }

  inline typename SampleSelectorBH::EL_sample_type* get_last_generated_sample(void)
  {
    switch(Self::s_selector_hybrid_mode)
      {
      case SELECTOR_MAIN   : return this->m_main_selector.get_last_generated_sample(); break;
      case SELECTOR_HYBRID : return this->m_hybrid_selector.get_last_generated_sample(); break;
      default              : assert(false);
      }   
  }
  
private:
  
  template <class LandscapeExplorer, class ExplorerParameters>
  void load_init_point(LandscapeExplorer& landscape, ExplorerParameters& parameters)const
    {
      std::ifstream in(Self::s_init_filename.c_str());
      while(!in.eof())
	{
	  typename SampleSelectorBH::EL_sample_type* s = new typename SampleSelectorBH::EL_sample_type();
	  in >> *s;
	  if(in.eof() || s->dimension() == 0)
	    delete s;
	  else
	    {
	      s->set_height();
	      landscape.insert(parameters, s);
	    }
	}
      in.close();
    }
};


template <class SampleSelectorBH, class SampleSelectorHybridizer> 
std::string T_Sample_selector_hybrid_for_BH<SampleSelectorBH, SampleSelectorHybridizer>::s_init_filename = "";

template <class SampleSelectorBH, class SampleSelectorHybridizer>
typename T_Sample_selector_hybrid_for_BH<SampleSelectorBH, SampleSelectorHybridizer>::Selector_hybrid_mode
T_Sample_selector_hybrid_for_BH<SampleSelectorBH, SampleSelectorHybridizer>::
s_selector_hybrid_mode = T_Sample_selector_hybrid_for_BH<SampleSelectorBH, SampleSelectorHybridizer>::SELECTOR_MAIN;

template <class SampleSelectorBH, class SampleSelectorHybridizer>
unsigned T_Sample_selector_hybrid_for_BH<SampleSelectorBH, SampleSelectorHybridizer>::s_nb_main_selector = 100;

template <class SampleSelectorBH, class SampleSelectorHybridizer>
unsigned T_Sample_selector_hybrid_for_BH<SampleSelectorBH, SampleSelectorHybridizer>::s_nb_hybrid_selector = 1;  


template <class ELSampleType, class Quencher>
class T_Sample_extender_for_BH
{
public:
  
  typedef T_Sample_extender_for_BH<ELSampleType, Quencher> Self;

  typedef ELSampleType                                     EL_sample_type;

  typedef typename EL_sample_type::FT                      FT;
  
private:

  Quencher              m_quencher;

  unsigned              m_nb_attempts;

  unsigned              m_nb_fails_delta;

  static unsigned       s_adaptative_stepsize;

  static FT             s_target_proba_min;
  
public:
  
  inline T_Sample_extender_for_BH(void)
    : m_nb_attempts(0),
      m_nb_fails_delta(0)
  {
  }
    
  void add_options(boost::program_options::options_description& options)const
  {
    options.add_options()
      ("adaptative-stepsize", boost::program_options::value<unsigned>(&Self::s_adaptative_stepsize)->default_value(5), "Adapt the step size each N fails to extend (default is 5).")
      ("proba-stepsize", boost::program_options::value<FT>(&Self::s_target_proba_min)->default_value(0.8), "Probability to change the step size each N fails to extend.");
  }
  
  bool check_options(std::string& message)const
  {
    std::ostringstream oss;
    if(Self::s_target_proba_min < 0 || Self::s_target_proba_min > 1)
      {
	oss << "Error: probability of changing step size should be in [0, 1] but is set to " << Self::s_target_proba_min << " !";
	message = oss.str();
	return false;
      }
    
    return true;
  }
  
  std::string get_output_prefix(void)const
  {
    std::ostringstream oss;
    
    if(Self::s_adaptative_stepsize > 0)
      oss << "_stepsize_" << Self::s_adaptative_stepsize << "_";
    if(Self::s_target_proba_min != 0.8)
      oss << "_proba_stepsize_" << Self::s_target_proba_min << "_";

    std::string prefix = oss.str();
    while(prefix.find_first_of('.') != std::string::npos)
      prefix.replace(prefix.find_first_of('.'), 1, "_dot_");
    
    return prefix;
  }
  
  template <class LandscapeExplorer, class ExplorerParameters, class Moveset>
  typename LandscapeExplorer::EL_sample_type* operator()(LandscapeExplorer& landscape, ExplorerParameters& parameters, Moveset& moveset)
  {
    std::pair<bool, EL_sample_type*> q(false, NULL);
    while(!q.first)
      {
	EL_sample_type* e = moveset(landscape, parameters, landscape.get_selection());
	q = this->m_quencher(e);

	this->m_nb_attempts++;
	      
	if(!q.first)
	  continue;

	q.second->set_height();
	if(parameters.are_identical(landscape.get_sample(landscape.get_selection()), q.second))
	  {
	    q.first = false;
	    delete q.second;
	    this->m_nb_fails_delta++;
	    parameters.set_displace_delta(landscape, this->get_new_displace_delta(landscape, parameters));
	  }
      }

    return q.second;
  }

private:

  template <class LandscapeExplorer, class ExplorerParameters>
  inline FT get_new_displace_delta(LandscapeExplorer& landscape, ExplorerParameters& parameters)
  {
    if(this->m_nb_attempts % Self::s_adaptative_stepsize == 0)
      {
	FT proba = 1 - (double)this->m_nb_fails_delta / (double) this->m_nb_attempts;
	if(proba < Self::s_target_proba_min)
	  return parameters.get_displace_delta(landscape) / parameters.get_tau_Dmf(landscape);
	else
	  return parameters.get_displace_delta(landscape) * parameters.get_tau_Dmf(landscape);
      }
    return parameters.get_displace_delta(landscape);
  }
 
};//end class T_Sample_extender_for_BH

template <class ELSampleType, class Quencher>
unsigned
T_Sample_extender_for_BH<ELSampleType, Quencher>::s_adaptative_stepsize = 5;
    
template <class ELSampleType, class Quencher>
typename T_Sample_extender_for_BH<ELSampleType, Quencher>::FT
T_Sample_extender_for_BH<ELSampleType, Quencher>::s_target_proba_min = 0.8;

#endif
