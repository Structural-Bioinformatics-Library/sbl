#ifndef _LANDSCAPE_EXPLORER_BH_WITH_HYBRID_SELECTOR_HPP_
#define _LANDSCAPE_EXPLORER_BH_WITH_HYBRID_SELECTOR_HPP_

#ifndef _LANDSCAPE_EXPLORER_BASINS_HOPPING_HPP_
#include "Landscape_explorer_basins_hopping.hpp"
#endif

template <class ELSampleType, class Quencher, class SampleRandomGenerator, class LandscapeExplorerHybridizer>
class T_Landscape_explorer_BH_with_hybrid_selector : public T_Landscape_explorer_basins_hopping<ELSampleType, Quencher, SampleRandomGenerator>
{
public:

  typedef T_Landscape_explorer_BH_with_hybrid_selector<ELSampleType, Quencher, SampleRandomGenerator, LandscapeExplorerHybridizer> Self;

  typedef T_Landscape_explorer_basins_hopping<ELSampleType, Quencher, SampleRandomGenerator> Base;

  class Sample_selector
  {
  public:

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

    typename Base::Sample_selector m_main_selector;

    typename LandscapeExplorerHybridizer::Sample_selector m_hybrid_selector;
    
  public:

    inline Sample_selector(void)
      : m_nb_selection(0),
	m_main_selector(),
	m_hybrid_selector()
    {
    }

    void add_options(boost::program_options::options_description& options)const
    {
      options.add_options()
	("init-sample", boost::program_options::value<std::string>(&Sample_selector::s_init_filename), "File listing the initial samples.")
	("nb-main-selector", boost::program_options::value<unsigned>(&Sample_selector::s_nb_main_selector)->default_value(100), "Number of consecutive selections with the main selector.")
	("nb-hybrid-selector", boost::program_options::value<unsigned>(&Sample_selector::s_nb_hybrid_selector)->default_value(1), "Number of consecutive selections with the hybrid selector.");
    }

    bool check_options(std::string& message)const
    {
      std::ostringstream oss;
      if(Sample_selector::s_nb_main_selector == 0)
	{
	  oss << "Error: Number of consecutive selections of main selector cannot be 0 !";
	  message = oss.str();
	  return false;
	}
      if(Sample_selector::s_nb_hybrid_selector == 0)
	{
	  oss << "Error: Number of consecutive selections of hybrid selector cannot be 0 !";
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
      oss << "_main_select_" << Sample_selector::s_nb_main_selector << "_";
      if(Sample_selector::s_nb_hybrid_selector > 1)
	oss << "_hybrid_select_" << Sample_selector::s_nb_hybrid_selector << "_";

      std::string prefix = oss.str();
      while(prefix.find_first_of('.') != std::string::npos)
	prefix.replace(prefix.find_first_of('.'), 1, "_dot_");

      return prefix;
    }             

    template <class ExplorerParameters>
    typename Base::EL_sample_rep operator()(Self& landscape, ExplorerParameters& parameters)
    {
      typename Base::EL_sample_rep s;

      if(landscape.get_number_of_samples() == 0)
	{
	  //if no file provided, the other selectors manage this case
	  if(Sample_selector::s_init_filename.compare("") != 0)
	    this->load_init_point(landscape, parameters);
	}
      
      switch(Sample_selector::s_selector_hybrid_mode)
	{
	case SELECTOR_MAIN   : s = this->m_main_selector(landscape, parameters); break;
	case SELECTOR_HYBRID : s = this->m_hybrid_selector(landscape, parameters); break;
	}
      this->m_nb_selection++;
      switch(Sample_selector::s_selector_hybrid_mode)
	{
	case SELECTOR_MAIN   :
	  if(Sample_selector::s_nb_main_selector == this->m_nb_selection)
	    {
	      this->m_nb_selection = 0;
	      Sample_selector::s_selector_hybrid_mode = SELECTOR_HYBRID;
	    }
	  break;
	case SELECTOR_HYBRID :
	  if(Sample_selector::s_nb_hybrid_selector == this->m_nb_selection)
	    {
	      this->m_nb_selection = 0;
	      Sample_selector::s_selector_hybrid_mode = SELECTOR_MAIN;
	    }
	  break;                  
	}                   
      
      return s;
    }

    static inline typename Base::EL_sample_type* get_last_generated_sample(void)
    {
      switch(Sample_selector::s_selector_hybrid_mode)
	{
	case SELECTOR_MAIN   : return Base::Sample_selector::get_last_generated_sample(); break;
	case SELECTOR_HYBRID : return LandscapeExplorerHybridizer::Sample_selector::get_last_generated_sample(); break;
	default              : assert(false);
	}   
    }
    
  private:
    
    template <class ExplorerParameters>
    void load_init_point(Self& landscape, ExplorerParameters& parameters)const
    {
      std::ifstream in(Sample_selector::s_init_filename.c_str());
      while(!in.eof())
	{
	  typename Base::EL_sample_type* s = new typename Base::EL_sample_type();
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

};


template <class ELSampleType, class Quencher, class SampleRandomGenerator, class LandscapeExplorerHybridizer> 
std::string T_Landscape_explorer_BH_with_hybrid_selector<ELSampleType, Quencher, SampleRandomGenerator, LandscapeExplorerHybridizer>::Sample_selector::s_init_filename = "";

template <class ELSampleType, class Quencher, class SampleRandomGenerator, class LandscapeExplorerHybridizer>
typename T_Landscape_explorer_BH_with_hybrid_selector<ELSampleType, Quencher, SampleRandomGenerator, LandscapeExplorerHybridizer>::Sample_selector::Selector_hybrid_mode
T_Landscape_explorer_BH_with_hybrid_selector<ELSampleType, Quencher, SampleRandomGenerator, LandscapeExplorerHybridizer>::Sample_selector::
s_selector_hybrid_mode = T_Landscape_explorer_BH_with_hybrid_selector<ELSampleType, Quencher, SampleRandomGenerator, LandscapeExplorerHybridizer>::Sample_selector::SELECTOR_MAIN;

template <class ELSampleType, class Quencher, class SampleRandomGenerator, class LandscapeExplorerHybridizer>
unsigned T_Landscape_explorer_BH_with_hybrid_selector<ELSampleType, Quencher, SampleRandomGenerator, LandscapeExplorerHybridizer>::Sample_se\
lector::s_nb_main_selector = 100;

template <class ELSampleType, class Quencher, class SampleRandomGenerator, class LandscapeExplorerHybridizer>
unsigned T_Landscape_explorer_BH_with_hybrid_selector<ELSampleType, Quencher, SampleRandomGenerator, LandscapeExplorerHybridizer>::Sample_se\
lector::s_nb_hybrid_selector = 1;  

#endif
