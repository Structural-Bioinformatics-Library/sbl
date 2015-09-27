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

template <class ELSampleType, class Quencher, class SampleSelector>
class T_Landscape_explorer_basins_hopping
{
public:

  typedef T_Landscape_explorer_basins_hopping<ELSampleType, Quencher, SampleSelector> Self;

  typedef SampleSelector Sample_selector;

  typedef ELSampleType                                                EL_sample_type;

  typedef typename ELSampleType::FT                                   FT;

  typedef std::vector<EL_sample_type*>                                Samples_container;

  typedef unsigned                                                    EL_sample_rep;

private:
  
  Samples_container m_samples;

  Quencher          m_quencher;

  bool              m_has_selection;
  
  EL_sample_rep     m_selection;

  Sample_selector   m_sample_selector;
  
public:
  
  inline T_Landscape_explorer_basins_hopping(void)
    : m_has_selection(false)
  {
  }

  inline Sample_selector& get_selector(void)
  {
    return this->m_sample_selector;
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
  
  inline unsigned get_number_of_samples(void)const
  {
    return this->m_samples.size();
  }
  inline EL_sample_rep get_last_sample(void)const
  {
    return this->m_samples.size() - 1;
  }
  inline EL_sample_type* get_sample(EL_sample_rep s)
  {
    return this->m_samples[s];
  }
  inline EL_sample_type* get_quenched_sample(EL_sample_type* s)
  {
    std::pair<bool, EL_sample_type*> p = this->m_quencher(s);
    if(p.first)
      {
	p.second->set_height();
	return p.second;
      }
    else
      return NULL;
  }

  inline unsigned get_number_of_connected_components(void)const
  {
    return 1;
  }

  template <class Parameters>
  inline void insert(Parameters& parameters, EL_sample_type* s)
  {
    if(parameters.are_identical(s, this->get_sample(this->get_last_sample())))
      return;
    
    EL_sample_type* q = NULL;
    while(q == NULL)
      q = this->get_quenched_sample(s);
    this->m_samples.push_back(q);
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
    static inline ELSampleType* get_last_generated_sample(void)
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

#endif
