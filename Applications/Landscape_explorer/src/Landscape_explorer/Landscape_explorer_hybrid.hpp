#ifndef _LANDSCAPE_EXPLORER_HYBRID_HPP_
#define _LANDSCAPE_EXPLORER_HYBRID_HPP_

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#ifndef _BOOST_FILESYSTEM_HPP_
#define _BOOST_FILESYSTEM_HPP_
#include <boost/filesystem.hpp>
#endif


template <class LandscapeExplorerMain, class LandscapeExplorerHybridizer>
class T_Landscape_explorer_hybrid : public LandscapeExplorerMain
{
public:

  typedef T_Landscape_explorer_hybrid<LandscapeExplorerMain, LandscapeExplorerHybridizer> Self;

  typedef LandscapeExplorerMain                                                           Base;
  
  //We have to hybridize the selectors and to factorize the selectors
  class Sample_selector
  {

  private:

    static std::string s_init_filename;
    
    static FT          s_height_epsilon;
    
    static FT          s_distance_epsilon;
    
  public:
    
    void add_options(boost::program_options::options_description& options)const
    {
      options.add_options()
	("init-sample", boost::program_options::value<std::string>(&Sample_selector::s_init_filename), "File listing the initial samples.")
	("height-epsilon", boost::program_options::value<FT>(&Sample_selector::s_height_epsilon)->default_value(0.001), "Epsilon value on the height under which two samples are considered to be identical.")
	("distance-epsilon", boost::program_options::value<FT>(&Sample_selector::s_distance_epsilon)->default_value(0.001), "Second epsilon value on the distance under which two samples are considered to be identical.");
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
      if(Sample_selector::s_distance_epsilon <= 0)
	{
	  oss << "Error: Epsilon value should be strictely positive but is set to " << Sample_selector::s_distance_epsilon << " !";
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
      oss << "_epsd_" << Sample_selector::s_distance_epsilon << "_";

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

      EL_sample_type* g = new EL_sample_type(landscape.generate());
      g->set_height();
      if(landscape.m_generated_sample != NULL)
	delete landscape.m_generated_sample;
      landscape.m_generated_sample = g;
      EL_sample_rep s = landscape.get_sample_rep(landscape.find_nearest_sample(g));
      landscape.set_selection(s);
      return s;
    }
    
    static bool are_identical(Self& landscape, EL_sample_type* p, EL_sample_type* q)
    {
      if(CGAL::abs(q->get_height() - p->get_height()) >= Sample_selector::s_height_epsilon)
      	return false;

      return landscape.get_distance(p, q) < Sample_selector::s_distance_epsilon;
    }

  private:
    
    template <class ExplorerParameters>
    void load_init_point(Self& landscape, ExplorerParameters& parameters)const
    {
      std::ifstream in(Sample_selector::s_init_filename.c_str());
      while(!in.eof())
	{
	  EL_sample_type* s = new EL_sample_type();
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

template <class LandscapeExplorerMain, class LandscapeExplorerHybridizer, class Quencher>
std::string T_Landscape_explorer_hybrid<LandscapeExplorerMain, LandscapeExplorerHybridizer, Quencher>::Sample_selector::s_init_filename = "";

template <class LandscapeExplorerMain, class LandscapeExplorerHybridizer, class Quencher>
typename T_Landscape_explorer_hybrid<LandscapeExplorerMain, LandscapeExplorerHybridizer, Quencher>::FT
T_Landscape_explorer_hybrid<LandscapeExplorerMain, LandscapeExplorerHybridizer, Quencher>::Sample_selector::s_height_epsilon = 0.001;

template <class LandscapeExplorerMain, class LandscapeExplorerHybridizer, class Quencher>
typename T_Landscape_explorer_hybrid<LandscapeExplorerMain, LandscapeExplorerHybridizer, Quencher>::FT
T_Landscape_explorer_hybrid<LandscapeExplorerMain, LandscapeExplorerHybridizer, Quencher>::Sample_selector::s_distance_epsilon = 0.001;


#endif
