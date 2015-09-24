#ifndef _LANDSCAPE_EXPLORER_TRRT_WITH_QUENCH_HPP_
#define _LANDSCAPE_EXPLORER_TRRT_WITH_QUENCH_HPP_

#ifndef LANDSCAPE_EXPLORER_WITH_QUENCH 
#define LANDSCAPE_EXPLORER_WITH_QUENCH  
#endif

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

template <class ELSampleType, class SampleRandomGenerator, class SearchEngine, class IsLowerSample, class Quencher>
class T_Landscape_explorer_TRRT_with_quench
{
public:

  typedef T_Landscape_explorer_TRRT_with_quench<ELSampleType, SampleRandomGenerator, SearchEngine, IsLowerSample, Quencher> Self;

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

  typedef std::set<EL_sample_type*, IsLowerSample>          EL_sample_type_set;

  typedef SBL::CADS::Union_find_default                     Union_find;

private:
  
  Tree          m_tree;

  bool          m_has_selection;

  EL_sample_rep m_selection;

  EL_sample_type* m_generated_sample;
  
  SampleRandomGenerator m_generator;

  Quencher              m_quencher;

  SearchEngine          m_search_engine;

  EL_sample_type_to_rep_map m_type_to_rep_map;

  Union_find            m_ufe;

  EL_sample_type_set    m_minima;
  
public:
  
  inline T_Landscape_explorer_TRRT_with_quench(void)
    : m_has_selection(false),
      m_generated_sample(NULL)
  {
  }
  
  inline ~T_Landscape_explorer_TRRT_with_quench(void)
  {
    if(this->m_generated_sample != NULL)
      delete this->m_generated_sample;
    this->m_generated_sample = NULL;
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
  
  inline EL_sample_type generate(void)
  {
    return this->m_generator();
  }
  
  inline EL_sample_type* find_nearest_sample(EL_sample_type* s)
  {
    return this->m_search_engine(s, true);
  }
  
  inline FT get_distance(EL_sample_type* p, EL_sample_type* q)
  {
    return this->m_search_engine.get_distance(p, q);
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
	
	EL_sample_rep v = this->get_sample_rep(this->find_nearest_sample(s));
	if(v != this->get_selection())
	  {
	    boost::add_edge(v, u, this->m_tree);
	    this->m_ufe.union_sets(this->m_ufe[u], this->m_ufe[v]);
	  }
      }
    this->m_search_engine.insert(s);
    parameters.update_after_insertion(*this, this->get_last_sample());

    //Quench the inserted sample and record the minimum if successfuly
    //quenched and not already existing.
    
    EL_sample_type* q = this->get_quenched_sample(s);
    if(q == NULL)
      return;
    q->set_height();
    
    std::pair<typename EL_sample_type_set::const_iterator, typename EL_sample_type_set::const_iterator>
      equal_range = this->m_minima.equal_range(q);

    //If an element has been found equal to q, we pass
    if(equal_range.first != equal_range.second)
      return;
    
    //If there is an element that is strictely larger, we check that it is not identical to q
    if(equal_range.first != this->m_minima.end())
      {
	if(Sample_selector::are_identical(*this, q, *equal_range.first))
	  return;
      }
    //If there is a lower element, we also check that it is not identical to q
    if(equal_range.first != this->m_minima.begin())
      {
	equal_range.first--;
	if(Sample_selector::are_identical(*this, q, *equal_range.first))
	  return;
      }

    //Otherwise, q is definitively not found in the minima, we insert it.
    this->m_minima.insert(q); 
  }

  inline EL_sample_type* get_last_generated_sample(void)
  {
    return this->m_generated_sample;
  }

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

template <class ELSampleType, class SampleRandomGenerator, class SearchEngine, class IsLowerSample, class Quencher>
std::string T_Landscape_explorer_TRRT_with_quench<ELSampleType, SampleRandomGenerator, SearchEngine, IsLowerSample, Quencher>::Sample_selector::s_init_filename = "";

template <class ELSampleType, class SampleRandomGenerator, class SearchEngine, class IsLowerSample, class Quencher>
typename T_Landscape_explorer_TRRT_with_quench<ELSampleType, SampleRandomGenerator, SearchEngine, IsLowerSample, Quencher>::FT
T_Landscape_explorer_TRRT_with_quench<ELSampleType, SampleRandomGenerator, SearchEngine, IsLowerSample, Quencher>::Sample_selector::s_height_epsilon = 0.001;

template <class ELSampleType, class SampleRandomGenerator, class SearchEngine, class IsLowerSample, class Quencher>
typename T_Landscape_explorer_TRRT_with_quench<ELSampleType, SampleRandomGenerator, SearchEngine, IsLowerSample, Quencher>::FT
T_Landscape_explorer_TRRT_with_quench<ELSampleType, SampleRandomGenerator, SearchEngine, IsLowerSample, Quencher>::Sample_selector::s_distance_epsilon = 0.001;


#endif
