#ifndef _LANDSCAPE_EXPLORER_TRRT_HPP_
#define _LANDSCAPE_EXPLORER_TRRT_HPP_

#ifndef LANDSCAPE_EXPLORER_WITH_GENERATED_SAMPLE
#define LANDSCAPE_EXPLORER_WITH_GENERATED_SAMPLE
#endif

#ifndef _BOOST_PROGRAM_OPTIONS_HPP_
#define _BOOST_PROGRAM_OPTIONS_HPP_
#include <boost/program_options.hpp>
#endif

#ifndef _SBL_CADS_UNION_FIND_HPP_
#include <SBL/CADS/Union_find.hpp>
#endif


#ifndef _BOOST_FILESYSTEM_HPP_
#define _BOOST_FILESYSTEM_HPP_
#include <boost/filesystem.hpp>
#endif

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include<boost/graph/adjacency_list.hpp>
#endif

#ifndef _BOOST_GRAPH_CONNECTED_COMPONENTS_HPP_
#define _BOOST_GRAPH_CONNECTED_COMPONENTS_HPP_
#include <boost/graph/connected_components.hpp>
#endif

template <class ELSampleType, class SampleRandomGenerator, class SearchEngine, class IsLowerSample>
class T_Landscape_explorer_TRRT
{
public:

  typedef T_Landscape_explorer_TRRT<ELSampleType, SampleRandomGenerator, SearchEngine, IsLowerSample> Self;

  class Sample_selector;

  typedef ELSampleType                                      EL_sample_type;

  typedef typename ELSampleType::FT                         FT;

  typedef boost::adjacency_list<boost::vecS,
				boost::vecS,
				boost::undirectedS,
				EL_sample_type*>            Tree;

  typedef boost::graph_traits<Tree>                         Tree_traits;
  
  typedef typename Tree_traits::vertex_descriptor           EL_sample_rep;

  typedef std::map<EL_sample_type*, EL_sample_rep>          EL_sample_type_to_rep_map;

  typedef SBL::CADS::Union_find_default                     Union_find;

private:
  
  Tree          m_tree;

  bool          m_has_selection;

  EL_sample_rep m_selection;

  EL_sample_type_to_rep_map m_type_to_rep_map;

  Union_find            m_ufe;

public:
  
  inline T_Landscape_explorer_TRRT(void)
    : m_has_selection(false)
  {
  }
  
  inline ~T_Landscape_explorer_TRRT(void)
  {
  }
  
private:
  
  inline EL_sample_rep get_selection(void)const
  {
    return this->m_selection;
  }
  inline void set_selection(EL_sample_rep s)
  {
    this->m_has_selection = true;
    this->m_selection = s;
  }
  
  inline FT get_distance(EL_sample_type* p, EL_sample_type* q)
  {
    return Sample_selector::s_search_engine.get_distance(p, q);
  }
  inline EL_sample_rep get_sample_rep(EL_sample_type* s)
  {
    return this->m_type_to_rep_map[s];
  }

public:
  
  inline unsigned get_number_of_samples(void)const
  {
    return boost::num_vertices(this->m_tree);
  }
  inline EL_sample_rep get_last_sample(void)const
  {
    return boost::num_vertices(this->m_tree) - 1;
  }
  inline EL_sample_type* get_sample(EL_sample_rep s)
  {
    return this->m_tree[s];
  }

  inline unsigned get_number_of_connected_components(void)const
  {
    return this->m_ufe.get_number_of_independent_sets();
  }

  template <class Parameters>
  inline void insert(Parameters& parameters, EL_sample_type* s)
  {
    if(this->m_has_selection && Sample_selector::are_identical(*this, s, this->get_sample(this->m_selection)))
      return;
    
    EL_sample_rep u = boost::add_vertex(s, this->m_tree);
    this->m_ufe.make_set();
    this->m_type_to_rep_map.insert(std::make_pair(s, u));

    if(this->m_has_selection)
      {
	boost::add_edge(this->get_selection(), u, this->m_tree);
	this->m_ufe.union_sets(this->m_ufe[u], this->m_ufe[this->get_selection()]);
	
	EL_sample_rep v = this->get_sample_rep(Sample_selector::find_nearest_sample(s));
	if(v != this->get_selection())
	  {
	    boost::add_edge(v, u, this->m_tree);
	    this->m_ufe.union_sets(this->m_ufe[u], this->m_ufe[v]);
	  }
      }
    Sample_selector::s_search_engine.insert(s);
    parameters.update_after_insertion(*this, this->get_last_sample());
     
  }

  inline EL_sample_type* get_last_generated_sample(void)
  {
    return Sample_selector::s_last_generated_sample;
  }

  class Sample_selector
  {
    friend class T_Landscape_explorer_TRRT<ELSampleType, SampleRandomGenerator, SearchEngine, IsLowerSample>;

  private:

    static std::string s_init_filename;
    
    static FT          s_height_epsilon;
    
    static FT          s_distance_epsilon;

    static EL_sample_type* s_last_generated_sample;
  
    SampleRandomGenerator m_generator;

    static SearchEngine   s_search_engine;
    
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
	      EL_sample_type* g = new EL_sample_type(this->m_generator());
	      g->set_height();
	      landscape.insert(parameters, g);
	    }
	}

      if(Sample_selector::s_last_generated_sample != NULL)
	delete Sample_selector::s_last_generated_sample;
      Sample_selector::s_last_generated_sample = new EL_sample_type(this->m_generator());
      Sample_selector::s_last_generated_sample->set_height();
      EL_sample_rep s = landscape.get_sample_rep(Sample_selector::find_nearest_sample(Sample_selector::s_last_generated_sample));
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
  
    static inline EL_sample_type* find_nearest_sample(EL_sample_type* s)
    {
      return Sample_selector::s_search_engine(s, true);
    }
    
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

template <class ELSampleType, class SampleRandomGenerator, class SearchEngine, class IsLowerSample>
std::string T_Landscape_explorer_TRRT<ELSampleType, SampleRandomGenerator, SearchEngine, IsLowerSample>::Sample_selector::s_init_filename = "";

template <class ELSampleType, class SampleRandomGenerator, class SearchEngine, class IsLowerSample>
typename T_Landscape_explorer_TRRT<ELSampleType, SampleRandomGenerator, SearchEngine, IsLowerSample>::FT
T_Landscape_explorer_TRRT<ELSampleType, SampleRandomGenerator, SearchEngine, IsLowerSample>::Sample_selector::s_height_epsilon = 0.001;

template <class ELSampleType, class SampleRandomGenerator, class SearchEngine, class IsLowerSample>
typename T_Landscape_explorer_TRRT<ELSampleType, SampleRandomGenerator, SearchEngine, IsLowerSample>::FT
T_Landscape_explorer_TRRT<ELSampleType, SampleRandomGenerator, SearchEngine, IsLowerSample>::Sample_selector::s_distance_epsilon = 0.001;

template <class ELSampleType, class SampleRandomGenerator, class SearchEngine, class IsLowerSample>
ELSampleType*
T_Landscape_explorer_TRRT<ELSampleType, SampleRandomGenerator, SearchEngine, IsLowerSample>::Sample_selector::s_last_generated_sample = NULL;


template <class ELSampleType, class SampleRandomGenerator, class SearchEngine, class IsLowerSample>
SearchEngine
T_Landscape_explorer_TRRT<ELSampleType, SampleRandomGenerator, SearchEngine, IsLowerSample>::Sample_selector::s_search_engine;

#endif
