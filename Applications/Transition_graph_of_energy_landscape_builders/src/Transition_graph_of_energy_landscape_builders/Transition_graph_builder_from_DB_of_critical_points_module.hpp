#ifndef _SBL_MODULES_TRANSITION_GRAPH_BUILDERFROM_DB_OF_CRITICAL_POINTS_MODULE_HPP_
#define _SBL_MODULES_TRANSITION_GRAPH_BUILDERFROM_DB_OF_CRITICAL_POINTS_MODULE_HPP_


#include <SBL/Modules/Module_base.hpp>
#include <SBL/Models/Sample_manipulators.hpp>
#include <SBL/CADS/Union_find.hpp>

namespace SBL
{
  namespace Modules
  {

    //List of classes
    template<class ModuleTraits>
    class T_Transition_graph_builder_from_DB_of_critical_points_module;

    template<class ModuleTraits>
    class T_Transition_graph_builder_from_DB_of_critical_points_module: public SBL::Modules::Module_base
    {

    public:

      typedef T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleTraits> Self;

      typedef SBL::Modules::Module_base                        Base;

      typedef typename ModuleTraits::Transition_graph_traits   Transition_graph_traits;

      typedef typename Transition_graph_traits::Graph          Transition_graph;

      typedef typename ModuleTraits::EL_sample_rep             EL_sample_rep;

      typedef SBL::CADS::Union_find_default                    Union_find;
      
      //Attributes

    private:

      //Input minima
      std::vector<EL_sample_rep>* m_minima;

      //Input transitions
      std::vector<EL_sample_rep>* m_transitions;

      //Input edges
      std::vector<std::pair<unsigned, unsigned> >* m_edges;

      //Input weights, if any
      std::vector<double>*                         m_weights;

      static bool                 s_discard_loops;

      static int                  s_split_graphs;

      unsigned                    m_num_vertices;

      unsigned                    m_num_edges;

      std::list<Transition_graph> m_graphs;
  
    public:

      inline T_Transition_graph_builder_from_DB_of_critical_points_module(void);

      inline T_Transition_graph_builder_from_DB_of_critical_points_module(const Self& other);

      //! @}
      //! \name Input Accessors
      //! @{
    
    public:

      inline boost::program_options::options_description add_options(void)const;

      inline std::vector<EL_sample_rep>*& get_minima(void);

      inline std::vector<EL_sample_rep>*& get_transitions(void);

      inline std::vector<std::pair<unsigned, unsigned> >*& get_edges(void);

      inline std::vector<double>*& get_weights(void);
      
      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(bool verbose, std::ostream& out);

      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void)const;

      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out);

      //! \copydoc SBL::Modules::Module_base::clone
      inline Self* clone(void)const;

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void)const;

      //! @}
      //! \name Optional Requirements
      //! @{
    
    public:

      inline std::string get_output_prefix(void)const;

      inline void report(const std::string& prefix);

      //! @}
      //! \name Internal Methods
      //! @{
    
    private:

      template <class InputIterator>
      inline unsigned get_number_of_vertices(InputIterator begin, InputIterator end)const;

      template <class WeightsContainer, class InputIterator>
      inline void build_minima(unsigned n, const WeightsContainer& weights, InputIterator begin, InputIterator end, Transition_graph& G);

      template <class EdgesContainer, class InputIterator>
      inline void build_transitions(const EdgesContainer& edges, InputIterator begin, InputIterator end, Transition_graph& G);

    };//end T_Transition_graph_builder_from_DB_of_critical_points_module

    //Implementation

    template<class ModuleTraits>
    bool T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleTraits>::s_discard_loops = false;

    template<class ModuleTraits>
    int T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleTraits>::s_split_graphs = -1;

    template<class ModuleTraits>
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleTraits>::
    T_Transition_graph_builder_from_DB_of_critical_points_module(void)  
      : Base(),
	m_minima(NULL),
	m_transitions(NULL),
	m_edges(NULL),
	m_weights(NULL),
	m_num_vertices(0),
	m_num_edges(0)
    {
    }

    template<class ModuleTraits>
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleTraits>::
    T_Transition_graph_builder_from_DB_of_critical_points_module(const Self& other)  
      : Base(),
	m_minima(NULL),
	m_transitions(NULL),
	m_edges(NULL),
	m_weights(NULL),
	m_num_vertices(0),
	m_num_edges(0)
    {
    }

    template<class ModuleTraits>
    boost::program_options::options_description
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleTraits>::
    add_options(void)const
    {
      boost::program_options::options_description options("Transition Graph Builder from DB of Critical Points");
      options.add_options()
	("discard-loops", boost::program_options::value<bool>(&Self::s_discard_loops)->default_value(false)->implicit_value(true), "Discard all the transition states incident to only one minimum.")
      	("split-graph", boost::program_options::value<int>(&Self::s_split_graphs)->default_value(-1)->implicit_value(0), "If non-negative, split the output graph per c.c. and remove c.c. with less than the input number of vertices.");
      return options;
    }


    template<class ModuleTraits>
    std::vector<typename T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleTraits>::EL_sample_rep>*& 
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleTraits>::
    get_minima(void)
    {
      return this->m_minima;
    }

    template<class ModuleTraits>
    std::vector<typename T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleTraits>::EL_sample_rep>*& 
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleTraits>::
    get_transitions(void)
    {
      return this->m_transitions;
    }

    template<class ModuleTraits>
    std::vector<std::pair<unsigned, unsigned> >*&
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleTraits>::
    get_edges(void)
    {
      return this->m_edges;
    }
  

    template<class ModuleTraits>
    std::vector<double>*&
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleTraits>::
    get_weights(void)
    {
      return this->m_weights;
    }
  
    template<class ModuleTraits>
    void
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleTraits>::
    run(bool verbose, std::ostream& out)
    {
      this->m_graphs.clear();

      this->m_num_vertices = this->get_number_of_vertices(this->m_edges->begin(), this->m_edges->end());
      this->m_num_edges = this->m_edges->size();

      this->m_graphs.push_back(Transition_graph());
      if(verbose)
	out << "Building vertices of the transition graph..." << std::endl;
      this->build_minima(this->m_num_vertices, *this->m_weights, this->m_minima->begin(), this->m_minima->end(), this->m_graphs.front());
      if(verbose)
	out << "Building edges of the transition graph..." << std::endl;
      this->build_transitions(*this->m_edges, this->m_transitions->begin(), this->m_transitions->end(), this->m_graphs.front());

      if(Self::s_split_graphs >= 0)
	{
	  if(verbose)
	    out << "Splitting the graph..." << std::endl;

	  Union_find uf;
	  for(unsigned i = 0; i < this->m_minima->size(); i++)
	    uf.make_set();
	  for(unsigned i = 0; i < this->m_transitions->size(); i++)
	    uf.make_set();
	  for(unsigned i = 0; i < this->m_edges->size(); i++)
	    {
	      //union the minima with the transition
	      uf.union_sets(uf[(*this->m_edges)[i].first], uf[(*this->m_edges)[i].second]);
	      uf.union_sets(uf[(*this->m_edges)[i].first], uf[i + this->m_minima->size()]);
	    }

	  unsigned i = 0;
	  for(typename Union_find::Leaders_iterator it = uf.leaders_begin(); it != uf.leaders_end(); it++, i++)
	    {
	      std::list<EL_sample_rep> minima;
	      std::vector<double> weights;
	      std::list<EL_sample_rep> transitions;
	      std::vector<std::pair<unsigned, unsigned> > edges;
	      for(typename Union_find::Independent_set_iterator jt = uf.independent_set_begin(*it); jt != uf.independent_set_end(*it); jt++)
		if((*jt)->get_union_find_index() < this->m_minima->size())
		  {
		    minima.push_back((*this->m_minima)[(*jt)->get_union_find_index()]);
		    weights.push_back((*this->m_weights)[(*jt)->get_union_find_index()]);
		  }
		else
		  {
		    transitions.push_back((*this->m_transitions)[(*jt)->get_union_find_index() - this->m_minima->size()]);
		    edges.push_back((*this->m_edges)[(*jt)->get_union_find_index() - this->m_minima->size()]);
		  }
	      unsigned num_vertices = this->get_number_of_vertices(edges.begin(), edges.end());
	      if(minima.size() >= Self::s_split_graphs)
		{
		  this->m_graphs.push_back(Transition_graph());
		  if(verbose)
		    out << "Building vertices of connected component " << i << " / " << uf.get_number_of_independent_sets() << " ..." << std::endl;
		  this->build_minima(num_vertices, weights, minima.begin(), minima.end(), this->m_graphs.back());
		  if(verbose)
		    out << "Building edges of connected component " << i << " / " << uf.get_number_of_independent_sets() << " ..." << std::endl;
		  this->build_transitions(edges, transitions.begin(), transitions.end(), this->m_graphs.back());
		}

	      
	    }

	}

      
      
    }
  
    template<class ModuleTraits>
    bool
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleTraits>::
    is_runnable(void)const
    {
      return this->m_minima != NULL && this->m_edges != NULL;
    }
  
    template<class ModuleTraits>
    void
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleTraits>::
    statistics(std::ostream& out)
    {
      out << " Transition Graph Builder statistics..." << std::endl;
      out << Transition_graph_traits::num_minima(this->m_graphs.front()) << " minima in graph." << std::endl;
      out << Transition_graph_traits::num_transition_states(this->m_graphs.front()) << " transition states in graph." << std::endl;
      out <<  (this->m_num_edges - Transition_graph_traits::num_transition_states(this->m_graphs.front())) << " discarded transition(s)." << std::endl;
      if(Self::s_split_graphs >= 0)
	{
	  out << "Graph splitted in " << (this->m_graphs.size() - 1) << " pieces." << std::endl;
	}
    }
  
    template<class ModuleTraits>
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleTraits>*
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleTraits>::
    clone(void)const
    {
      return new Self(*this);
    }
  
    template<class ModuleTraits>
    std::string
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleTraits>::
    get_name(void)const
    {
      return "SBL::Modules::T_Transition_graph_builder_from_DB_of_critical_points_module";
    }
    
    template<class ModuleTraits>
    std::string
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleTraits>::
    get_output_prefix(void)const
    {
      if(Self::s_discard_loops)
	return "_dicard_loops_";
      else
	return "";
    }    
  
    template<class ModuleTraits>
    void
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleTraits>::
    report(const std::string& prefix)
    {
      std::ofstream out((prefix + "_tg.xml").c_str());
      boost::archive::xml_oarchive* archive = new boost::archive::xml_oarchive(out);
      *archive << boost::serialization::make_nvp("transition_graph", this->m_graphs.front());
      delete archive;
      out.close();
      typename std::list<Transition_graph>::const_iterator it = this->m_graphs.begin();
      it++;
      for(unsigned i = 1; it != this->m_graphs.end(); it++, i++)
	{
	  std::ostringstream oss;
	  oss << prefix << "_tg_" << i << "_V_" << boost::num_vertices(*it) << "_E_" << boost::num_edges(*it) << ".xml";
	  std::ofstream out(oss.str().c_str());
	  boost::archive::xml_oarchive* archive = new boost::archive::xml_oarchive(out);
	  *archive << boost::serialization::make_nvp("transition_graph", *it);
	  delete archive;
	  out.close();

	}
    }

    template<class ModuleTraits>
    template <class InputIterator>
    unsigned
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleTraits>::
    get_number_of_vertices(InputIterator begin, InputIterator end)const
    {
      std::set<unsigned> vertices;
      for(InputIterator it = begin; it != end; it++)
	{
	  vertices.insert((*it).first);
	  vertices.insert((*it).second);
	}
      return *vertices.rbegin() + 1;
    }

    template<class ModuleTraits>
    template <class WeightsContainer, class InputIterator>
    void
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleTraits>::
    build_minima(unsigned n, const WeightsContainer& weights, InputIterator begin, InputIterator end, Transition_graph& G)
    {
      for(unsigned i = 0; i < n; i++)
	{
	  typename Transition_graph_traits::Minimum m;
	  if(begin == end)
	    {
	      m = Transition_graph_traits::add_minimum(G);
	      SBL::Models::default_sample(G[m]); 
	    }
	  else
	    {
	      EL_sample_rep sample = *begin;
	      m = Transition_graph_traits::add_minimum(sample, G);
	      begin++;
	    }
	  if(this->m_weights != NULL)
	    Transition_graph_traits::set_weight(G, m, weights[i]);
	  else
	    Transition_graph_traits::set_weight(G, m, 1./n);
	}
    }

    template<class ModuleTraits>
    template <class EdgesContainer, class InputIterator>
    void
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleTraits>::
    build_transitions(const EdgesContainer& edges, InputIterator begin, InputIterator end, Transition_graph& G)
    {
      for(unsigned i = 0; i < edges.size(); i++)
	if(!Self::s_discard_loops || edges[i].first != edges[i].second)
	  {
	    if(begin == end)
	      {
		SBL::Models::default_sample(G[Transition_graph_traits::add_transition_state(edges[i].first, edges[i].second, G).first]);
	      }
	    else
	      {
		EL_sample_rep sample = *begin;
		if(SBL::Models::get_sample(G[edges[i].first]).get_height() < SBL::Models::get_sample(sample).get_height() &&
		   SBL::Models::get_sample(G[edges[i].second]).get_height() < SBL::Models::get_sample(sample).get_height())
		  Transition_graph_traits::add_transition_state(edges[i].first, edges[i].second, sample, G);
		else
		  {
		    std::cerr << "Warning: found transition lower than incident minima !" << std::endl;
		    std::cerr << "min " << edges[i].first  << ": " << SBL::Models::get_sample(G[edges[i].first]).get_height() << std::endl;
		    std::cerr << "min " << edges[i].second << ": " << SBL::Models::get_sample(G[edges[i].second]).get_height() << std::endl;
		    std::cerr << "ts :" << SBL::Models::get_sample(sample).get_height() << std::endl;
		  }
		begin++;
	      }
	  }
	else
	  {
	    if(begin != end)
	      begin++;
	  }
    }
    
  }//end namespace Modules
  
}//end namespace SBL


#endif
