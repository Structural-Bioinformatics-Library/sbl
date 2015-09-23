#ifndef _LANDSCAPE_EXPLORER_BASINS_HOPPING_HPP_
#define _LANDSCAPE_EXPLORER_BASINS_HOPPING_HPP_

#ifndef LANDSCAPE_EXPLORER_WITH_QUENCH  
#define LANDSCAPE_EXPLORER_WITH_QUENCH  
#endif

//No generation : LANDSCAPE_EXPLORER_WITH_GENERATED_SAMPLE

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif


#ifndef _BOOST_FILESYSTEM_HPP_
#define _BOOST_FILESYSTEM_HPP_
#include <boost/filesystem.hpp>
#endif

template <class ELSampleType, class Quencher, class SampleRandomGenerator>
class T_Landscape_explorer_basins_hopping
{
public:

  typedef T_Landscape_explorer_basins_hopping<ELSampleType, Quencher, SampleRandomGenerator> Self;
  
  class Sample_selector;

  typedef ELSampleType                                                EL_sample_type;

  typedef typename ELSampleType::FT                                   FT;

  typedef std::vector<EL_sample_type*>                                Samples_container;

  typedef unsigned                                                    EL_sample_rep;

private:
  
  Samples_container m_samples;

  Quencher          m_quencher;
  
  SampleRandomGenerator m_generator;
  
private:
  
  inline EL_sample_type generate(void)
  {
    return this->m_generator();
  }
  
public:
  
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
    if(Sample_selector::are_identical(*this, s, this->get_sample(this->get_last_sample())))
      return;
    
    EL_sample_type* q = NULL;
    while(q == NULL)
      q = this->get_quenched_sample(s);
    this->m_samples.push_back(q);
    parameters.update_after_insertion(*this, this->get_last_sample());
  }

  class Sample_selector
  {

  private:

    static std::string s_init_filename;
    
    static FT          s_height_epsilon;
    
  public:
    
    void add_options(boost::program_options::options_description& options)const
    {
      options.add_options()
	("init-sample", boost::program_options::value<std::string>(&Sample_selector::s_init_filename), "File listing one initial sample.")
	("height-epsilon", boost::program_options::value<FT>(&Sample_selector::s_height_epsilon)->default_value(0.001), "Epsilon value on the height under which two samples are considered to be identical.");
    }
    
    bool check_options(std::string& message)const
    {
      std::ostringstream oss;
      if(Sample_selector::s_height_epsilon <= 0)
	{
	  oss << "Error: Epsilon value should be strictely positive but is set to " << Sample_selector::s_height_epsilon << " !";
	  message = oss.str();
	  return false;
	}
      if(Sample_selector::s_init_filename.compare("") != 0)
	{
	  try
	    {
	      std::ifstream in(Sample_selector::s_init_filename.c_str());
	      in.close();
	    }
	  catch(std::exception e)
	    {
	      std::ostringstream oss;
	      oss << "Error: cannot open this init file with a sample: " << Sample_selector::s_init_filename;
	      return false;	  
	    }
	}

      return true;
    }
    
    std::string get_output_prefix(void)const
    {
      std::ostringstream oss;
      oss << "_init_file_" << boost::filesystem::path(Sample_selector::s_init_filename).stem().string() << "_";
      oss << "_epsh_" << Sample_selector::s_height_epsilon << "_";

      std::string prefix = oss.str();
      while(prefix.find_first_of('.') != std::string::npos)
	prefix.replace(prefix.find_first_of('.'), 1, "_dot_");
      
      return prefix;
    }
    
    template <class ExplorerParameters>
    EL_sample_rep operator()(Self& landscape, ExplorerParameters& parameters)const
    {
      if(landscape.get_number_of_samples() == 0)
	{
	  if(Sample_selector::s_init_filename.compare("") != 0)
	    this->load_init_point(landscape, parameters);
	  else
	    {
	      EL_sample_type* g = new EL_sample_type(landscape.generate());
	      g->set_height();
	      landscape.insert(parameters, g);
	    }
	}
      
      return landscape.get_last_sample();
    }
    
    static bool are_identical(Self& landscape, EL_sample_type* p, EL_sample_type* q)
    {
      return CGAL::abs(q->get_height() - p->get_height()) < Sample_selector::s_height_epsilon;
    }

  private:
    
    template <class ExplorerParameters>
    void load_init_point(Self& landscape, ExplorerParameters& parameters)const
    {
      std::ifstream in(Sample_selector::s_init_filename.c_str());
      EL_sample_type* s = new EL_sample_type();
      in >> *s;
      in.close();
      s->set_height();
      landscape.insert(parameters, s);
    }
  };

};

template <class ELSampleType, class Quencher, class SampleRandomGenerator>
std::string T_Landscape_explorer_basins_hopping<ELSampleType, Quencher, SampleRandomGenerator>::Sample_selector::s_init_filename = "";

template <class ELSampleType, class Quencher, class SampleRandomGenerator>
typename T_Landscape_explorer_basins_hopping<ELSampleType, Quencher, SampleRandomGenerator>::FT
T_Landscape_explorer_basins_hopping<ELSampleType, Quencher, SampleRandomGenerator>::Sample_selector::s_height_epsilon = 0.001;


#endif
