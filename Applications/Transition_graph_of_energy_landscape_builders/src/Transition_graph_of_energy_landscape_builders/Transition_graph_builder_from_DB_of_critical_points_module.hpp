// All rights reserved.
//
// This file is part of the STRUCTURAL BIOINFORMATICS LIBRARY (SBL, see http://sbl.inria.fr).
// Inria freely grants, for the duration of the copyright, the worldwide non-exclusive right
// to use this file for non-commercial research purposes only.
// This file remains at your institution and is not published, distributed, 
// or otherwise transferred or made available to other than institution employees
// and students involved in research under your supervision.
//
// NO COMMERCIAL USE, EXPLOITATION NOR DISTRIBUTION IS AUTHORIZED BY THIS LICENSE. 
// PLEASE CONTACT Inria IF SUCH USE IS DESIRED (sbl-contact@inria.fr).
//
// This file is provided "as is" and user undertakes to use the file on its own and entire liability. 
// Any express or implied warranties, including, but not limited to, the implied warranties of merchantability 
// and fitness for a particular purpose are disclaimed.
//
// You should have received a copy of the license along with SBL (see LICENSE.txt). 
// If not, see <http://sbl.inria.fr/license>
//
// Author(s)     : Frédéric Cazals <frederic.cazals@inria.fr>
//                 Tom Dreyfus <tom.dreyfus@inria.fr>
//                 Christine Roth <christine.roth@inria.fr>
//                
//

#ifndef _TRANSITION_GRAPH_BUILDER_FROM_DB_OF_CRITICAL_POINTS_MODULE_HPP_
#define _TRANSITION_GRAPH_BUILDER_FROM_DB_OF_CRITICAL_POINTS_MODULE_HPP_

/**
   \file Transition_graph_builder_from_DB_of_critical_points_module.hpp

   \brief Module building a transition graph from a data base of minima, transitions and weights over those conformations.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth
 */


#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_CADS_UNION_FIND_HPP_
#include <SBL/CADS/Union_find.hpp>
#endif

#include <boost/archive/xml_oarchive.hpp>

namespace SBL
{
  namespace Modules
  {

    //List of classes
    template<class ModuleTraits>
    class T_Transition_graph_builder_from_DB_of_critical_points_module;


    /**
       \sbl_add_package_internal_class{Transition_graph_of_energy_landscape_builders,
       \class T_Transition_graph_builder_from_DB_of_critical_points_module
      
       \brief Module building a transition graph from a data base of minima\, transitions and weights over those conformations.
      
       \details Module building a transition graph from a data base of minima\, transitions and possibly weights over those conformations.
       If weights are not provided\, uniform weight 1/n scheme is used.
       
       \tparam ModuleTraits Traits class defining the types Graph representing the transition graph and EL_sample_rep representing a conformation with a height
       }
    */
    template<class ModuleTraits>
    class T_Transition_graph_builder_from_DB_of_critical_points_module: public SBL::Modules::Module_base
    {

    public:

      typedef T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleTraits> Self;
      typedef SBL::Modules::Module_base                                                  Base;
      typedef typename ModuleTraits::Transition_graph_traits                             Transition_graph_traits;
      typedef typename Transition_graph_traits::Graph                                    Transition_graph;
      typedef typename ModuleTraits::EL_sample_rep                                       EL_sample_rep;
      typedef SBL::CADS::Union_find_default                                              Union_find;
      
      //Attributes
      //! \name Attributes
      //! @{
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

      inline boost::program_options::options_description add_options(void) override;
      inline std::vector<EL_sample_rep>*& get_minima(void);
      inline std::vector<EL_sample_rep>*& get_transitions(void);
      inline std::vector<std::pair<unsigned, unsigned> >*& get_edges(void);
      inline std::vector<double>*& get_weights(void);
      
      //! @}
      //! \name Mandatory Requirements
      //! @{
    
    public:

      //! \copydoc SBL::Modules::Module_base::run
      inline void run(unsigned verbose, std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::is_runnable
      inline bool is_runnable(void) const override;

      //! \copydoc SBL::Modules::Module_base::statistics
      inline void statistics(std::ostream& out) override;

      //! \copydoc SBL::Modules::Module_base::clone
      inline Self* clone(void)const;

      //! \copydoc SBL::Modules::Module_base::get_name
      inline std::string get_name(void) const override;

      //! @}
      //! \name Optional Requirements
      //! @{
    
    public:

      inline std::string get_output_prefix(void) const override;

      inline void report(const std::string& prefix) override;

      //! @}
      //! \name Internal Methods
      //! @{
    
    private:

      template <class InputIterator>
      inline unsigned get_number_of_vertices(InputIterator begin, InputIterator end)const;

      template <class WeightsContainer, class ConformationsContainer>
      inline void build_minima(unsigned n, const WeightsContainer* weights, const ConformationsContainer* minima, Transition_graph& G);

      template <class EdgesContainer, class ConformationsContainer, class MinimaToVerticesMap>
      inline void build_transitions(const EdgesContainer& edges, const ConformationsContainer* transitions, Transition_graph& G, const MinimaToVerticesMap& mtv_map);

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
    add_options(void)
    {
      boost::program_options::options_description options("Transition Graph Builder from DB of Critical Points");
      options.add_options()
	("discard-loops", boost::program_options::bool_switch(&Self::s_discard_loops)->default_value(false)->implicit_value(true), "Discard all the transition states incident to only one minimum.")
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
    run(unsigned verbose, std::ostream& out)
    {
      this->m_graphs.clear();

      this->m_num_vertices = this->get_number_of_vertices(this->m_edges->begin(), this->m_edges->end());
      this->m_num_edges = this->m_edges->size();

      this->m_graphs.push_back(Transition_graph());
      if(verbose)
	out << "Building vertices of the transition graph..." << std::endl;
      this->build_minima(this->m_num_vertices, this->m_weights, this->m_minima, this->m_graphs.front());
      if(verbose)
	out << "Building edges of the transition graph..." << std::endl;
      std::vector<typename Transition_graph_traits::Minimum> mtv_map;
      for(unsigned i = 0;i < this->m_num_vertices; i++)
	mtv_map.push_back(i);
      this->build_transitions(*this->m_edges, this->m_transitions, this->m_graphs.front(), mtv_map);

      // graph split into cc, and those with less than Self::s_split_graphs vertices are removed
      if(Self::s_split_graphs >= 0)
	{
	  if(verbose)
	    out << "Splitting the graph..." << std::endl;

	  Union_find uf;
	  std::vector<typename Transition_graph_traits::Minimum> mtv_map;
	  for(unsigned i = 0; i < this->m_num_vertices; i++)
	    {
	      uf.make_set();
	      mtv_map.push_back(i);
	    }
	  for(unsigned i = 0; i < this->m_num_edges; i++)
	    uf.make_set();
	  for(unsigned i = 0; i < this->m_edges->size(); i++)
	    {
	      //union the minima with the transition
	      assert(uf[(*this->m_edges)[i].first ]->get_union_find_index() == (*this->m_edges)[i].first);
	      assert(uf[(*this->m_edges)[i].second ]->get_union_find_index() == (*this->m_edges)[i].second);
	      assert(uf[i + this->m_num_vertices]->get_union_find_index() == i + this->m_num_vertices);
	      uf.union_sets(uf[(*this->m_edges)[i].first ], uf[i + this->m_num_vertices]);
	      uf.union_sets(uf[(*this->m_edges)[i].second], uf[i + this->m_num_vertices]);
	    }

	  unsigned i = 0;
	  std::list<typename Union_find::Vertex*> garbage_leaders;
	  for(typename Union_find::Leaders_iterator it = uf.leaders_begin(); it != uf.leaders_end(); it++, i++)
	    {
	      std::vector<EL_sample_rep> minima;
	      std::vector<double> weights;
	      std::vector<EL_sample_rep> transitions;
	      std::vector<std::pair<unsigned, unsigned> > edges;
	      int num_vertices = 0;
	      for(typename Union_find::Independent_set_iterator jt = uf.independent_set_begin(*it); jt != uf.independent_set_end(*it); jt++)
		if((*jt)->get_union_find_index() < this->m_num_vertices)
		  {
		    mtv_map[(*jt)->get_union_find_index()] = num_vertices;
		    num_vertices++;
		    if(this->m_minima != NULL)
		      minima.push_back((*this->m_minima)[(*jt)->get_union_find_index()]);
		    if(this->m_weights != NULL)
		      weights.push_back((*this->m_weights)[(*jt)->get_union_find_index()]);
		  }
		else
		  {
		    if(this->m_transitions != NULL)
		      transitions.push_back((*this->m_transitions)[(*jt)->get_union_find_index() - this->m_num_vertices]);
		    edges.push_back((*this->m_edges)[(*jt)->get_union_find_index() - this->m_num_vertices]);
		  }
	    

	      if(num_vertices < Self::s_split_graphs)
		{
		  garbage_leaders.push_back(*it);
		  continue;
		}

	      this->m_graphs.push_back(Transition_graph());
	      if(verbose)
		out << "Building " << num_vertices << " vertices of connected component " << (i+1) << " / " << uf.get_number_of_independent_sets() << " ..." << std::endl;
	      this->build_minima(num_vertices, &weights, &minima, this->m_graphs.back());
	      if(verbose)
		out << "Building " << edges.size() << " edges of connected component " << (i+1) << " / " << uf.get_number_of_independent_sets() << " ..." << std::endl;
	      this->build_transitions(edges, &transitions, this->m_graphs.back(), mtv_map);
	    }

	  //build the garbage graph
	  std::vector<EL_sample_rep> minima;
	  std::vector<double> weights;
	  std::vector<EL_sample_rep> transitions;
	  std::vector<std::pair<unsigned, unsigned> > edges;
	  unsigned num_vertices = 0;
	  for(typename std::list<typename Union_find::Vertex*>::iterator it = garbage_leaders.begin(); it != garbage_leaders.end(); it++)
	    for(typename Union_find::Independent_set_iterator jt = uf.independent_set_begin(*it); jt != uf.independent_set_end(*it); jt++)
	      if((*jt)->get_union_find_index() < this->m_num_vertices)
		{
		  mtv_map[(*jt)->get_union_find_index()] = num_vertices;
		  num_vertices++;
		  if(this->m_minima != NULL)
		    minima.push_back((*this->m_minima)[(*jt)->get_union_find_index()]);
		  if(this->m_weights != NULL)
		    weights.push_back((*this->m_weights)[(*jt)->get_union_find_index()]);
		}
	      else
		{
		  if(this->m_transitions != NULL)
		    transitions.push_back((*this->m_transitions)[(*jt)->get_union_find_index() - this->m_num_vertices]);
		  edges.push_back((*this->m_edges)[(*jt)->get_union_find_index() - this->m_num_vertices]);
		}
	  
	  this->m_graphs.push_back(Transition_graph());
	  if(verbose)
	    out << "Adding " << num_vertices << " vertices to the garbage graph..." << std::endl;
	      this->build_minima(num_vertices, &weights, &minima, this->m_graphs.back());
	      if(verbose)
		out << "Adding " << edges.size() << " edges to the garbage graph..." << std::endl;
	      this->build_transitions(edges, &transitions, this->m_graphs.back(), mtv_map);

	}//end if split 
      
      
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
	  if(Transition_graph_traits::num_minima(this->m_graphs.back()) == 0)
	    out << "Graph splitted in " << (this->m_graphs.size() - 2) << " pieces." << std::endl;
	  else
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
      return "Transition_graph_of_energy_landscape_builders";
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
	  if(boost::num_vertices(*it) == 0)
	    continue;

	  std::ostringstream oss;
	  if(i + 1 == this->m_graphs.size())
	    oss << prefix << "_tg_garbage_V_" << boost::num_vertices(*it) << "_E_" << boost::num_edges(*it) << ".xml";
	  else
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

    // Create one graph vertex for each minimum
    // Possibly stores the corresponding conformation
    // Posibly store the corresponding weight
    template<class ModuleTraits>
    template <class WeightsContainer, class ConformationsContainer>
    void
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleTraits>::
    build_minima(unsigned n, const WeightsContainer* weights, const ConformationsContainer* minima, Transition_graph& G)
    {
      for(unsigned i = 0; i < n; i++)
	{
	  typename Transition_graph_traits::Minimum m;
	  if(minima == NULL || minima->empty())
	    {
	      m = Transition_graph_traits::add_minimum(G);
	    }
	  else
	    {
	      EL_sample_rep sample = (*minima)[i];
	      m = Transition_graph_traits::add_minimum(sample, G);
	    }
	  if(weights != NULL && !weights->empty())
	    Transition_graph_traits::set_weight(G, m, (*weights)[i]);
	  else
	    Transition_graph_traits::set_weight(G, m, 1./n);
	}
    }

    template<class ModuleTraits>
    template <class EdgesContainer, class ConformationsContainer, class MinimaToVerticesMap>
    void
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleTraits>::
    build_transitions(const EdgesContainer& edges, const ConformationsContainer* transitions, Transition_graph& G, const MinimaToVerticesMap& mtv_map)
    {
      for(unsigned i = 0; i < edges.size(); i++)
	if(!Self::s_discard_loops || edges[i].first != edges[i].second)
	  {
	    if(transitions != NULL && !transitions->empty())
	      {
		EL_sample_rep sample = (*transitions)[i];
		if(SBL::Models::T_Conformation_traits<EL_sample_rep>::get_height(G[mtv_map[edges[i].first]]) < SBL::Models::T_Conformation_traits<EL_sample_rep>::get_height(sample) &&
		   SBL::Models::T_Conformation_traits<EL_sample_rep>::get_height(G[mtv_map[edges[i].second]]) < SBL::Models::T_Conformation_traits<EL_sample_rep>::get_height(sample))
		  Transition_graph_traits::add_transition_state(mtv_map[edges[i].first], mtv_map[edges[i].second], sample, G);
		else
		  {
		    std::cerr << "Warning: ignoring transition lower than incident minimum(a) !" << std::endl;
		    std::cerr << "min of index " << edges[i].first  << ": " << SBL::Models::T_Conformation_traits<EL_sample_rep>::get_height(G[mtv_map[edges[i].first]]) << std::endl;
		    std::cerr << "min of index " << edges[i].second << ": " << SBL::Models::T_Conformation_traits<EL_sample_rep>::get_height(G[mtv_map[edges[i].second]]) << std::endl;
		    std::cerr << "ts :" << SBL::Models::T_Conformation_traits<EL_sample_rep>::get_height(sample) << std::endl;
		    double ts_min_1 = SBL::Models::T_Conformation_traits<EL_sample_rep>::get_height(sample)-SBL::Models::T_Conformation_traits<EL_sample_rep>::get_height(G[mtv_map[edges[i].first]]);
		    double ts_min_2 = SBL::Models::T_Conformation_traits<EL_sample_rep>::get_height(sample)-SBL::Models::T_Conformation_traits<EL_sample_rep>::get_height(G[mtv_map[edges[i].second]]);
		    std::cerr << "ts-min1:" << ts_min_1 << std::endl;
		    std::cerr << "ts-min2:" << ts_min_2 << std::endl;
		  }
	      }
	  }
    }
    
  }//end namespace Modules
  
}//end namespace SBL


#endif
