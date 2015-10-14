#ifndef _EXPLORATION_ALGORITHM_BASINS_HOPPING_HPP_
#define _EXPLORATION_ALGORITHM_BASINS_HOPPING_HPP_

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
class T_Exploration_algorithm_basins_hopping;
template <class ELSampleType, class SampleRandomGenerator>
class T_Sample_selector_for_BH;
template <class ELSampleType, class Quencher>
class T_Sample_extender_for_BH;


template <class ELSampleType, class SampleSelector, class SampleExtender>
class T_Exploration_algorithm_basins_hopping
{
public:

  typedef T_Exploration_algorithm_basins_hopping<ELSampleType, SampleSelector, SampleExtender> Self;

  typedef SampleSelector                                                                       Sample_selector;

  typedef SampleExtender                                                                       Sample_extender;

  typedef ELSampleType                                                                         EL_sample_type;

  typedef typename ELSampleType::FT                                                            FT;

  typedef std::vector<EL_sample_type*>                                                         Samples_container;

  typedef unsigned                                                                             EL_sample_rep;

private:
  
  Samples_container m_samples;

  bool              m_has_selection;
  
  EL_sample_rep     m_selection;

  Sample_selector   m_sample_selector;

  Sample_extender   m_sample_extender;
  
public:
  
  inline T_Exploration_algorithm_basins_hopping(void)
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

  template <class ExplorationParameters>
  inline void insert(ExplorationParameters& parameters, EL_sample_type* s)
  {
    if(this->m_sample_selector.is_existing(parameters, s))
      return;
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


  typedef typename EL_sample_type::FT                      FT;
  
  class Is_lower_sample
  {
    
    FT m_epsilon;
    
  public:

    inline Is_lower_sample(const FT& epsilon) : m_epsilon(epsilon) {}

    inline bool operator()(EL_sample_type* p, EL_sample_type* q)const
    {
      return p->get_height() + this->m_epsilon < q->get_height();
    }
  };
  
private:
  
  static std::string                              s_init_filename;
  
  SampleRandomGenerator                           m_generator;

  std::multiset<EL_sample_type*, Is_lower_sample>* m_samples;
  
public:

  inline T_Sample_selector_for_BH(void)
    : m_generator(),
      m_samples(NULL)
  {
  }

  inline ~T_Sample_selector_for_BH(void)
  {
    if(this->m_samples != NULL)
      delete this->m_samples;
  }
    
  template <class ExplorationAlgorithm>
  void update(ExplorationAlgorithm& explorer, typename ExplorationAlgorithm::EL_sample_rep s)
  {
    this->m_samples->insert(explorer.get_sample(s));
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
  
  template <class ExplorationAlgorithm, class ExplorationParameters>
  typename ExplorationAlgorithm::EL_sample_rep operator()(ExplorationAlgorithm& explorer, ExplorationParameters& parameters)
  {
      if(explorer.get_number_of_samples() == 0)
	{
	  std::cout << "initializing..." << std::endl;
	  if(this->m_samples == NULL)
	    this->m_samples = new std::multiset<EL_sample_type*, Is_lower_sample>(Is_lower_sample(parameters.get_height_epsilon()));
      
	  if(Self::s_init_filename.compare("") != 0)
	    this->load_init_point(explorer, parameters);
	  else
	    {
	      ELSampleType* g = new ELSampleType(this->m_generator());
	      g->set_height();
	      explorer.insert(parameters, g);
	    }
	}

      explorer.set_selection(explorer.get_last_sample());
      return explorer.get_last_sample();
    }


    //requirement but no last generated: return NULL
    inline ELSampleType* get_last_generated_sample(void)
    {
      return NULL;
    }    
  
  template <class ExplorationParameters>
  inline bool is_existing(ExplorationParameters& parameters, ELSampleType* s)
  {
    typename std::multiset<EL_sample_type*, Is_lower_sample>::iterator begin = this->m_samples->lower_bound(s);
    typename std::multiset<EL_sample_type*, Is_lower_sample>::iterator end = this->m_samples->upper_bound(s);
    for(typename std::multiset<EL_sample_type*, Is_lower_sample>::iterator it = begin; it != end; it++)
      if(parameters.are_identical(s, *it))
	return true;
    return false;
  }
    
  private:
    
  template <class ExplorationAlgorithm, class ExplorationParameters>
  void load_init_point(ExplorationAlgorithm& explorer, ExplorationParameters& parameters)const
  {
    std::ifstream in(Self::s_init_filename.c_str());
    ELSampleType* s = new ELSampleType();
    in >> *s;
    in.close();
    s->set_height();
    explorer.insert(parameters, s);
  }
};

template <class ELSampleType, class SampleRandomGenerator>
std::string T_Sample_selector_for_BH<ELSampleType, SampleRandomGenerator>::s_init_filename = "";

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
  
  template <class ExplorationAlgorithm, class ExplorationParameters, class Moveset>
  typename ExplorationAlgorithm::EL_sample_type* operator()(ExplorationAlgorithm& explorer, ExplorationParameters& parameters, Moveset& moveset)
  {
    std::pair<bool, EL_sample_type*> q;
    q.first = false;
    while(!q.first)
      {
	EL_sample_type* e = moveset(explorer, parameters, explorer.get_selection());
	q = this->m_quencher(e);

	this->m_nb_attempts++;
	      
	if(!q.first)
	  continue;

	q.second->set_height();
	if(parameters.are_identical(explorer.get_sample(explorer.get_selection()), q.second))
	  {
	    q.first = false;
	    delete q.second;
	    this->m_nb_fails_delta++;
	    parameters.set_displace_delta(explorer, this->get_new_displace_delta(explorer, parameters));
	  }
      }

    return q.second;
  }

private:

  template <class ExplorationAlgorithm, class ExplorationParameters>
  inline FT get_new_displace_delta(ExplorationAlgorithm& explorer, ExplorationParameters& parameters)
  {
    if(this->m_nb_attempts % Self::s_adaptative_stepsize == 0)
      {
	FT proba = 1 - (double)this->m_nb_fails_delta / (double) this->m_nb_attempts;
	if(proba < Self::s_target_proba_min)
	  return parameters.get_displace_delta(explorer) / parameters.get_tau_Dmf(explorer);
	else
	  return parameters.get_displace_delta(explorer) * parameters.get_tau_Dmf(explorer);
      }
    return parameters.get_displace_delta(explorer);
  }
 
};//end class T_Sample_extender_for_BH

template <class ELSampleType, class Quencher>
unsigned
T_Sample_extender_for_BH<ELSampleType, Quencher>::s_adaptative_stepsize = 5;
    
template <class ELSampleType, class Quencher>
typename T_Sample_extender_for_BH<ELSampleType, Quencher>::FT
T_Sample_extender_for_BH<ELSampleType, Quencher>::s_target_proba_min = 0.8;

#endif
