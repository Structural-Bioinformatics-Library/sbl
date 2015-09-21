#ifndef _LANDSCAPE_EXPLORER_BASINS_HOPPING_HPP_
#define _LANDSCAPE_EXPLORER_BASINS_HOPPING_HPP_

#ifndef LANDSCAPE_EXPLORER_WITH_QUENCH  
#define LANDSCAPE_EXPLORER_WITH_QUENCH  
#endif

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

template <class ELSampleType, class Quencher>
class T_Landscape_explorer_basins_hopping
{
public:

  typedef T_Landscape_explorer_basins_hopping<ELSampleType, Quencher> Self;

  typedef ELSampleType                                                EL_sample_type;

  typedef typename ELSampleType::FT                                   FT;

  typedef std::vector<EL_sample_type*>                                Samples_container;

  typedef unsigned                                                    EL_sample_rep;

private:
  
  Samples_container m_samples;

  Quencher          m_quencher;
  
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
  inline EL_sample_type* get_quenched_sample(EL_sample_rep s)
  {
    std::pair<bool, EL_sample_type*> p = this->m_quencher(this->m_samples[s]);
    if(p.first)
      return p.second;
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
    this->m_samples.push_back(s);
  }

  class Sample_selector
  {

  private:

    static std::string s_init_filename;
    
  public:
    
    void add_options(boost::program_options::options_description& options)const
    {
      options.add_options()
	("init-sample", boost::program_options::value<std::string>(&Sample_selector::s_init_filename), "File listing one initial sample.");
    }
    
    template <class ExplorerParameters>
    EL_sample_rep operator()(Self& landscape, ExplorerParameters& parameters)const
    {
      if(landscape.get_number_of_samples() == 0)
	this->load_init_point(landscape, parameters);
      
      return landscape.get_last_sample();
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

template <class ELSampleType, class Quencher>
std::string T_Landscape_explorer_basins_hopping<ELSampleType, Quencher>::Sample_selector::s_init_filename = "";


#endif
