#ifndef _EXPLORATION_ALGORITHM_TRRT_HPP_
#define _EXPLORATION_ALGORITHM_TRRT_HPP_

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

//List of classes
template <class ELSampleType, class SampleSelector, class SampleExtender>
class T_Exploration_algorithm_TRRT;
template <class ELSampleType, class SampleRandomGenerator, class SearchEngine>
class T_Sample_selector_for_TRRT;
template <class ELSampleType>
class T_Sample_extender_for_TRRT;


template <class ELSampleType, class SampleSelector, class SampleExtender>
class T_Exploration_algorithm_TRRT
{
public:

  typedef T_Exploration_algorithm_TRRT<ELSampleType, SampleSelector, SampleExtender> Self;

  typedef SampleSelector                                    Sample_selector;

  typedef SampleExtender                                    Sample_extender;
  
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
  
  Tree            m_tree;

  bool            m_has_selection;

  EL_sample_rep   m_selection;

  Union_find      m_ufe;

  Sample_selector m_selector;

  Sample_extender m_sample_extender;
  
public:
  
  inline T_Exploration_algorithm_TRRT(void)
    : m_has_selection(false)
  {
  }
  
  inline ~T_Exploration_algorithm_TRRT(void)
  {
  }

  inline Sample_selector& get_selector(void)
  {
    return this->m_selector;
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

  inline EL_sample_type* get_last_generated_sample(void)
  {
    return this->m_selector.get_last_generated_sample();
  }

  inline Sample_extender& get_extender(void)
  {
    return this->m_sample_extender;
  }       
  
  inline unsigned get_number_of_samples(void)const
  {
    return boost::num_vertices(this->m_tree);
  }
  inline EL_sample_type* get_sample(EL_sample_rep s)
  {
    return this->m_tree[s];
  }
  inline EL_sample_rep get_last_sample(void)const
  {
    return boost::num_vertices(this->m_tree) - 1;
  }
  inline EL_sample_type* get_last_minimum(void)
  {
    return NULL;
  }

  inline unsigned get_number_of_connected_components(void)const
  {
    return this->m_ufe.get_number_of_independent_sets();
  }
  
  template <class ExplorationParameters>
  inline void insert(ExplorationParameters& parameters, EL_sample_type* s)
  {
    if(this->get_number_of_samples() > 0 && this->get_selector().is_existing(parameters, s))
      return;
        
    EL_sample_rep u = boost::add_vertex(s, this->m_tree);
    this->m_ufe.make_set();

    if(this->m_has_selection)
      {
	boost::add_edge(this->get_selection(), u, this->m_tree);
	this->m_ufe.union_sets(this->m_ufe[u], this->m_ufe[this->get_selection()]);

	EL_sample_rep v = parameters.get_sample_rep(this->get_selector().find_nearest_sample(s));
	if(v != this->get_selection())
	  {
	    boost::add_edge(v, u, this->m_tree);
	    this->m_ufe.union_sets(this->m_ufe[u], this->m_ufe[v]);
	  }
      }
    parameters.update_after_insertion(*this, this->get_last_sample());
     
  }

  template <class OutputIterator>
  inline OutputIterator get_samples(OutputIterator out)const
  {
    for(typename Tree_traits::vertex_iterator it = boost::vertices(this->m_tree).first; it != boost::vertices(this->m_tree).second; it++)
      *out = this->m_tree[*it];
    return out;
  }

  template <class OutputIterator>
  inline OutputIterator get_minima(OutputIterator out)const
  {
    return out;
  }
};

template <class ELSampleType, class SampleRandomGenerator, class SearchEngine>
class T_Sample_selector_for_TRRT
{

public:

  typedef T_Sample_selector_for_TRRT<ELSampleType, SampleRandomGenerator, SearchEngine> Self;

  typedef ELSampleType                                                                   EL_sample_type;
  
private:
  
  static std::string s_init_filename;
  
  EL_sample_type* m_last_generated_sample;
  
  SampleRandomGenerator m_generator;

  SearchEngine   m_search_engine;
    
  public:

  inline T_Sample_selector_for_TRRT(void)
    : m_last_generated_sample(NULL)
  {
  }

  inline ~T_Sample_selector_for_TRRT(void)
  {
    if(this->m_last_generated_sample != NULL)
      delete this->m_last_generated_sample;
  }
  
  template <class ExplorationAlgorithm>
  void update(ExplorationAlgorithm& explorer, typename ExplorationAlgorithm::EL_sample_rep s)
  {
    this->m_search_engine.insert(explorer.get_sample(s));
  }
    
  void add_options(boost::program_options::options_description& options)const
  {
    options.add_options()
      ("init-sample", boost::program_options::value<std::string>(&Self::s_init_filename), "File listing the initial samples.");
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
    return oss.str();
  }
  
  template <class ExplorationAlgorithm, class ExplorationParameters>
  typename ExplorationAlgorithm::EL_sample_rep operator()(ExplorationAlgorithm& explorer, ExplorationParameters& parameters)
  {
    if(explorer.get_number_of_samples() == 0)
      {
	if(Self::s_init_filename.compare("") != 0)
	  this->load_init_point(explorer, parameters);
	else
	  {
	    EL_sample_type* g = new EL_sample_type(this->m_generator());
	    g->set_height();
	    explorer.insert(parameters, g);
	  }
      }

    if(this->m_last_generated_sample != NULL)
      delete this->m_last_generated_sample;
    this->m_last_generated_sample = new EL_sample_type(this->m_generator());
    this->m_last_generated_sample->set_height();
    typename ExplorationAlgorithm::EL_sample_rep s = parameters.get_sample_rep(this->find_nearest_sample(this->get_last_generated_sample()));
    explorer.set_selection(s);
    return s;
  }


  inline EL_sample_type* get_last_generated_sample(void)
  {
    return this->m_last_generated_sample;
  }                                 
     
  inline EL_sample_type* find_nearest_sample(EL_sample_type* s)
  {
    return this->m_search_engine(s, true);
  }
  
  template <class ExplorationParameters>
  inline bool is_existing(ExplorationParameters& parameters, ELSampleType* s)
  {
    return parameters.are_identical(s, this->find_nearest_sample(s));
  }

private:
  
  template <class ExplorationAlgorithm, class ExplorationParameters>
  void load_init_point(ExplorationAlgorithm& explorer, ExplorationParameters& parameters)const
  {
    std::ifstream in(Self::s_init_filename.c_str());
    bool is_corrupted = false;
    int dim = 0;
    while(!in.eof() && !is_corrupted)
      {
	EL_sample_type* s = new EL_sample_type();
	in >> *s;
	if(dim == 0)
	  dim = s->dimension();
	if(in.eof() || s->dimension() != dim)
	  {
	    is_corrupted = true;
	    delete s;
	  }
	else
	  {
	    s->set_height();
	    explorer.insert(parameters, s);
	  }
      }
    in.close();
  }
};

template <class ELSampleType, class SampleRandomGenerator, class SearchEngine>
std::string T_Sample_selector_for_TRRT<ELSampleType, SampleRandomGenerator, SearchEngine>::s_init_filename = "";

template <class ELSampleType>
class T_Sample_extender_for_TRRT
{
public:
  
  typedef T_Sample_extender_for_TRRT<ELSampleType> Self;
    
public:
  
  void add_options(boost::program_options::options_description& options)const
  {
  }
  
  bool check_options(std::string& message)const
  {
    return true;
  }
  
  std::string get_output_prefix(void)const
  {
    return "";
  }
  
  template <class ExplorationAlgorithm, class ExplorationParameters, class Moveset>
  typename ExplorationAlgorithm::EL_sample_type* operator()(ExplorationAlgorithm& explorer, ExplorationParameters& parameters, Moveset& moveset)
  {
    return moveset(explorer, parameters, explorer.get_selection());
  }
 
};//end class T_Sample_extender_for_TRRT

#endif
