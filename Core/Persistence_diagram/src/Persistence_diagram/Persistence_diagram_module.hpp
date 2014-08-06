#ifndef _PERSISTENCE_DIAGRAM_MODULE_HPP_
#define _PERSISTENCE_DIAGRAM_MODULE_HPP_

/**
   \file Persistence_diagram_module.hpp

   \brief Application's module for building the incremental persistence diagram from a collection of weighted edges

   \author Tom Dreyfus
 */

#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#define _BOOST_GRAPH_ADJACENCY_LIST_HPP_
#include <boost/graph/adjacency_list.hpp>
#endif

#ifndef _BOOST_GRAPH_KRUSKAL_MIN_SPANNING_TREE_HPP_
#define _BOOST_GRAPH_KRUSKAL_MIN_SPANNING_TREE_HPP_
#include <boost/graph/kruskal_min_spanning_tree.hpp>
#endif

#ifndef _SBL_GT_PERSISTENCE_DIAGRAM_FOR_CONNECTED_COMPONENTS_HPP_
#include <SBL/GT/Persistence_diagram_for_connected_components.hpp>
#endif

#ifndef _SBL_IO_PERSISTENCE_DIAGRAM_DRAWER_EPS_HPP_
#include <SBL/IO/Persistence_diagram_drawer_eps.hpp>
#endif

#ifndef _SBL_IO_DISCONNECTIVITY_TREE_EMBEDDER_HPP_
#include <SBL/IO/Disconnectivity_tree_embedder.hpp>
#endif

#ifndef _SBL_IO_DISCONNECTIVITY_TREE_DRAWER_EPS_HPP_
#include <SBL/IO/Disconnectivity_tree_drawer_eps.hpp>
#endif

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _BOOST_PROGRESS_HPP_
#define _BOOST_PROGRESS_HPP_
#include <boost/progress.hpp>
#endif


namespace SBL
{

  namespace Modules
  {

    //List of classes
    template <class ModuleInput, class ModuleTraits> class T_Persistence_diagram_module;

    /**
       \addPackageComponent{Persistence_diagram, T_Persistence_diagram_module,
       Application's module for building the alpha-complex of a molecular model.,

       \tparam ModuleTraits Traits class for the module (see \refUserManual{Persistence_diagram} user's manual).

       \tparam ModuleInput should define weighted_edges_begin and weighted_edges_end
       }
    */
    template <class ModuleInput, class ModuleTraits>
    class T_Persistence_diagram_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Persistence_diagram_module<ModuleInput, ModuleTraits> Self;

      typedef SBL::Modules::Module_base                                                           Base;

      //! @}
      //! \name Traits Requirements
      //! @{

    public:

      //! Type of the weight
      typedef typename ModuleTraits::FT              FT;

      //! Type of the index
      typedef typename ModuleTraits::Index_type      Index_type;

      typedef typename ModuleTraits::Edge            Edge;
      
      //! @}
      //! \name Internal Types
      //! @{

    private:

      typedef SBL::CADS::T_Union_find_contains_with_map<Index_type>                   Union_find;

      typedef SBL::GT::T_Persistence_diagram_for_connected_components<FT, true, Union_find> Persistence_diagram_increasing;

      typedef SBL::GT::T_Persistence_diagram_for_connected_components<FT, false, Union_find> Persistence_diagram_decreasing;

      struct Persistence_diagram
      {
	Persistence_diagram_increasing increasing;
	Persistence_diagram_decreasing decreasing;
      };

      typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::undirectedS, Index_type, 
				    boost::property<boost::edge_weight_t, FT> >                  Graph;

      typedef typename boost::graph_traits<Graph>::vertex_descriptor                             Graph_vertex;

      typedef typename boost::graph_traits<Graph>::edge_descriptor                               Graph_edge;

      typedef std::map<Index_type, Graph_vertex>                                                  Index_to_graph_vertex_map;

      //! \name Attributes
      //! @{

    private:

      //! Output diagram
      Persistence_diagram                          m_persistence_diagram;

      std::vector<unsigned>                        m_cc_sizes;

      bool                                         m_superlevelset_mode;

      bool                                         m_mst_filter;

      FT                                           m_persistence_threshold;

      //! @}
      //! \name Constructors
      //! @{
    
    public:
  
      //! Constructs the module.
      inline T_Persistence_diagram_module(void);
  
      //! Constructs the module.
      inline T_Persistence_diagram_module(const Self& other);

      //! \cond INTERNAL_PUBLIC_METHODS \brief Destructs the alpha-complex.
      inline ~T_Persistence_diagram_module(void);
      //! \endcond

      //! @}
      //! \name Accessors
      //! @{
    
    public:

      //! Const access to the diagram.
      inline const Persistence_diagram& get_persistence_diagram(void)const;

      //! Access to the diagram.
      inline Persistence_diagram& get_persistence_diagram(void);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      inline std::string get_output_prefix(void)const;

      //! Report high-level statistics on the built alpha-complex.
      inline void statistics(std::ostream& out);

      //! Report the alpha-complex in an output file.
      inline void report(const std::string& prefix);

      template <class InputIterator, class OutputIterator>
      inline OutputIterator filter_edges(InputIterator begin, InputIterator end, OutputIterator out);

      template <class InputIterator1, class InputIterator2, class PersistenceDiagram>
      inline void run(InputIterator1 begin1, InputIterator1 end1, InputIterator2 begin2, InputIterator2 end2, PersistenceDiagram& diagram, bool verbose, std::ostream& out);

      inline void run(Module_input& input, bool verbose, std::ostream& out);

      //! @}

    };//end class T_Persistence_diagram_module
  
    //Implementation

    template <class ModuleInput, class ModuleTraits>
    T_Persistence_diagram_module<ModuleInput, ModuleTraits>::
    T_Persistence_diagram_module(void)
      : Base("Persistence Diagram"),
	m_superlevelset_mode(false),
	m_mst_filter(false),
	m_persistence_threshold(-1)
    {
      Base::get_options()->add_options()
	("superlevelset-mode", boost::program_options::value<bool>(&this->m_superlevelset_mode)->default_value(false)->implicit_value(true),"Reverse the order of weights over the edges.")
	("mst-filter", boost::program_options::value<bool>(&this->m_mst_filter)->default_value(false)->implicit_value(true),"Filter edges by keeping only the ones remaining in the MST of input edges.")
	("persistence", boost::program_options::value<FT>(&this->m_persistence_threshold),"Filter persistences less than input value.");
    }

    template <class ModuleInput, class ModuleTraits>
    T_Persistence_diagram_module<ModuleInput, ModuleTraits>::
    T_Persistence_diagram_module(const Self& other)
      : Base()
    {
    }
  
    //! \cond INTERNAL_PUBLIC_METHODS
    template <class ModuleInput, class ModuleTraits>
    T_Persistence_diagram_module<ModuleInput, ModuleTraits>::
    ~T_Persistence_diagram_module(void)
    {
    }
    //! \endcond

    template <class ModuleInput, class ModuleTraits>
    const typename T_Persistence_diagram_module<ModuleInput, ModuleTraits>::Persistence_diagram&
    T_Persistence_diagram_module<ModuleInput, ModuleTraits>::
    get_persistence_diagram(void)const
    {
      return this->m_persistence_diagram;
    }

    template <class ModuleInput, class ModuleTraits>
    typename T_Persistence_diagram_module<ModuleInput, ModuleTraits>::Persistence_diagram&
    T_Persistence_diagram_module<ModuleInput, ModuleTraits>::
    get_persistence_diagram(void)
    {
      return this->m_persistence_diagram;
    }

    template <class ModuleInput, class ModuleTraits>
    std::string
    T_Persistence_diagram_module<ModuleInput, ModuleTraits>::
    get_output_prefix(void)const
    {
      std::string prefix = "";
      if(this->m_superlevelset_mode)
	prefix += "_superlevelset_mode_";
      if(this->m_mst_filter)
	prefix += "_mst_filter_";
      return prefix;
    }

    template <class ModuleInput, class ModuleTraits>
    template <class InputIterator, class OutputIterator>
    OutputIterator
    T_Persistence_diagram_module<ModuleInput, ModuleTraits>::
    filter_edges(InputIterator begin, InputIterator end, OutputIterator out)
    {
      Graph G;
      Index_to_graph_vertex_map vertices;
      for(InputIterator it = begin; it != end; it++)
	{
	  if(vertices.find((*it).second.first) == vertices.end())
	    vertices.insert(std::make_pair((*it).second.first, boost::add_vertex(G)));
	  if(vertices.find((*it).second.second) == vertices.end())
	    vertices.insert(std::make_pair((*it).second.second, boost::add_vertex(G)));

	  Graph_edge e = boost::add_edge(vertices[(*it).second.first], vertices[(*it).second.second], G).first;
	  if(this->m_superlevelset_mode)
	    boost::put(boost::edge_weight, G, e, -(*it).first);
	  else
	    boost::put(boost::edge_weight, G, e, (*it).first);
	}

      std::vector<Graph_edge> tree_edges;
      boost::kruskal_minimum_spanning_tree(G, std::back_inserter(tree_edges));
      for(unsigned i = 0; i < tree_edges.size(); i++)
	if(this->m_superlevelset_mode)
	  *out = std::make_pair(-boost::get(boost::edge_weight, G, tree_edges[i]), 
				Edge(G[boost::source(tree_edges[i], G)], G[boost::target(tree_edges[i], G)]));
	else
	  *out = std::make_pair(boost::get(boost::edge_weight, G, tree_edges[i]), 
				Edge(G[boost::source(tree_edges[i], G)], G[boost::target(tree_edges[i], G)]));
      
      return out;
    }

    template <class ModuleInput, class ModuleTraits>
    template <class InputIterator1, class InputIterator2, class PersistenceDiagram>
    void
    T_Persistence_diagram_module<ModuleInput, ModuleTraits>::
    run(InputIterator1 begin1, InputIterator1 end1, InputIterator2 begin2, InputIterator2 end2, PersistenceDiagram& diagram, bool verbose, std::ostream& out)
    {
      diagram.clear();
      this->m_cc_sizes.clear();
      boost::progress_display* show_progress;
      if(verbose)
	{
	  out << "Making the new connected components..." << std::endl;
	  show_progress = new boost::progress_display(std::distance(begin1, end1), out);
	}
      for(InputIterator1 it1 = begin1; it1 != end1; it1++)
	{
	  diagram.make_new_connected_component((*it1).second, (*it1).first);
	  this->m_cc_sizes.push_back(diagram.get_number_of_anchors());
	  if(verbose)
	    ++(*show_progress);
	}

      if(verbose)
	{
	  out << "Merging the connected components..." << std::endl;
	  delete show_progress;
	  show_progress = new boost::progress_display(std::distance(begin2, end2), out);
	}
      for(InputIterator2 it2 = begin2; it2 != end2; it2++)
	{
	  if(!diagram.is_existing((*it2).second.first))
	    diagram.make_new_connected_component((*it2).second.first, (*it2).first);
	    
	  if(!diagram.is_existing((*it2).second.second))
	    diagram.make_new_connected_component((*it2).second.second, (*it2).first);
	  
	  diagram.merge_connected_components((*it2).second.first, (*it2).second.second, (*it2).first);

	  this->m_cc_sizes.push_back(diagram.get_number_of_anchors());
	  if(verbose)
	    ++(*show_progress);
	}
    }

    template <class ModuleInput, class ModuleTraits>
    void
    T_Persistence_diagram_module<ModuleInput, ModuleTraits>::
    run(Module_input& input, bool verbose, std::ostream& out)
    {

      ModuleInput& input_spe = (ModuleInput&)input;    
      std::multimap<FT, Index_type> sorted_vertices;
      std::copy(input_spe.new_events_begin(), input_spe.new_events_end(), std::inserter(sorted_vertices, sorted_vertices.begin()));

      std::multimap<FT, Edge> sorted_edges;
      std::copy(input_spe.union_events_begin(), input_spe.union_events_end(), std::inserter(sorted_edges, sorted_edges.begin()));

      std::multimap<FT, Edge> filtered_edges;
      if(this->m_mst_filter)
	this->filter_edges(sorted_edges.begin(), sorted_edges.end(), std::inserter(filtered_edges, filtered_edges.begin()));
      else
	std::copy(sorted_edges.begin(), sorted_edges.end(), std::inserter(filtered_edges, filtered_edges.begin()));

      if(this->m_superlevelset_mode)
	{
	  this->run(sorted_vertices.rbegin(), sorted_vertices.rend(), filtered_edges.rbegin(), filtered_edges.rend(), this->m_persistence_diagram.decreasing, verbose, out);
	  if(this->m_persistence_threshold >= 0)
	    this->m_persistence_diagram.decreasing.simplify(this->m_persistence_threshold);
	}
      else
	{
	  this->run(sorted_vertices.begin(), sorted_vertices.end(), filtered_edges.begin(), filtered_edges.end(), this->m_persistence_diagram.increasing, verbose, out);
	  if(this->m_persistence_threshold >= 0)
	    this->m_persistence_diagram.increasing.simplify(this->m_persistence_threshold);
	}
    }

    template <class ModuleInput, class ModuleTraits>
    void
    T_Persistence_diagram_module<ModuleInput, ModuleTraits>::
    statistics(std::ostream& out)
    {
      if(this->m_superlevelset_mode)
	{
	  out << "-- " << this->m_persistence_diagram.decreasing.get_number_of_anchors() << " connected components" << std::endl;
	  out << "-- " << this->m_persistence_diagram.decreasing.get_number_of_basins() << " clusters" << std::endl;
	}
      else
	{
	  out << "-- " << this->m_persistence_diagram.increasing.get_number_of_anchors() << " connected components" << std::endl;
	  out << "-- " << this->m_persistence_diagram.decreasing.get_number_of_basins() << " basins" << std::endl;
	}

    }

    template <class ModuleInput, class ModuleTraits>
    void
    T_Persistence_diagram_module<ModuleInput, ModuleTraits>::
    report(const std::string& prefix)
    {

      std::vector<std::pair<FT, FT> > persistences;
      if(this->m_superlevelset_mode)
	this->m_persistence_diagram.decreasing.get_finite_persistence_intervals(std::back_inserter(persistences));
      else
	this->m_persistence_diagram.increasing.get_finite_persistence_intervals(std::back_inserter(persistences));

      SBL::IO::Persistence_diagram_drawer_eps drawer;
      std::ofstream out((prefix + "_persistences.eps").c_str());
      drawer(persistences.begin(), persistences.end(), out);
      out.close();

      std::ofstream out2((prefix + "_persistences.txt").c_str());
      std::copy(persistences.begin(), persistences.end(),std::ostream_iterator<std::pair<FT, FT> >(out2, "\n"));
      out2.close();

      std::ofstream out3((prefix + "_connected_components_sizes.txt").c_str());
      std::copy(this->m_cc_sizes.begin(), this->m_cc_sizes.end(),std::ostream_iterator<unsigned>(out3, "\n"));
      out3.close();

      //report the disconnectivity tree
      std::ofstream out4((prefix + "_disconnectivity_tree.eps").c_str());
      const typename Persistence_diagram_increasing::Disconnectivity_tree* dt;
      if(this->m_superlevelset_mode)
	dt = &this->m_persistence_diagram.decreasing.get_disconnectivity_tree();
      else
	dt = &this->m_persistence_diagram.increasing.get_disconnectivity_tree();
      
      double maximal_height;
      for(typename boost::graph_traits<typename Persistence_diagram_increasing::Disconnectivity_tree>::edge_iterator it = boost::edges(*dt).first; it != boost::edges(*dt).second; it++)
	if(it == boost::edges(*dt).first || boost::get(boost::edge_weight, *dt, *it) > maximal_height)
	  maximal_height = boost::get(boost::edge_weight, *dt, *it);
      for(typename boost::graph_traits<typename Persistence_diagram_increasing::Disconnectivity_tree>::vertex_iterator it = boost::vertices(*dt).first; it != boost::vertices(*dt).second; it++)
	if(it == boost::vertices(*dt).first || (*dt)[*it] > maximal_height)
	  maximal_height = (*dt)[*it];

      SBL::IO::T_Disconnectivity_tree_embedder<typename Persistence_diagram_increasing::Disconnectivity_tree> embedder(*dt);
      SBL::IO::T_Disconnectivity_tree_drawer_eps<SBL::IO::T_Disconnectivity_tree_embedder<typename Persistence_diagram_increasing::Disconnectivity_tree> > drawer_dt(embedder, maximal_height, out4);
      drawer_dt.set_straight_edges(true);
      // for(typename boost::graph_traits<typename Persistence_diagram_increasing::Disconnectivity_tree>::vertex_iterator it = boost::vertices(*dt).first; it != boost::vertices(*dt).second; it++)
      // 	drawer_dt(*it);
      for(typename boost::graph_traits<typename Persistence_diagram_increasing::Disconnectivity_tree>::edge_iterator it = boost::edges(*dt).first; it != boost::edges(*dt).second; it++)
	// drawer_dt(boost::source(*it, *dt), boost::target(*it, *dt), 
	// 	  boost::get(boost::edge_weight, *dt, *it));
	drawer_dt(*it, *dt);
      out4.close();

      std::vector<typename Union_find::Vertex*> anchors;
      if(this->m_superlevelset_mode)
	this->m_persistence_diagram.decreasing.get_persistent_anchors(std::back_inserter(anchors));
      else
	this->m_persistence_diagram.increasing.get_persistent_anchors(std::back_inserter(anchors));

      std::ofstream out5((prefix + "_connected_components.txt").c_str());
      for(unsigned i = 0; i < anchors.size(); i++)
	{
	  std::vector<typename Union_find::Vertex*> connected_component;
	  if(this->m_superlevelset_mode)
	    this->m_persistence_diagram.decreasing.get_connected_component(anchors[i], std::back_inserter(connected_component));
	  else
	    this->m_persistence_diagram.increasing.get_connected_component(anchors[i], std::back_inserter(connected_component));
	  
	  for(unsigned j = 0; j < connected_component.size(); j++)
	    out5 << connected_component[j]->data() << " " << anchors[i]->data() << std::endl;
	}
      out5.close();

    }

  }//end namespace Modules

}//end namespace SBL

#endif
