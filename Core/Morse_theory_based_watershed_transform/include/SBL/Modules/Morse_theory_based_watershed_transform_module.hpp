#ifndef _SBL_MODULES_MORSE_THEORY_BASED_WATERSHED_TRANSFORM_MODULE_HPP_
#define _SBL_MODULES_MORSE_THEORY_BASED_WATERSHED_TRANSFORM_MODULE_HPP_

/**
   \file Morse_theory_based_watershed_transform_module.hpp

   \brief Generic manager for reading arguments of the program and running the calculations.

   \author Tom Dreyfus
 */

#ifndef _STL_IOSTREAM_
#define _STL_IOSTREAM_
#include <iostream>
#endif


#ifndef _STL_FSTREAM_
#define _STL_FSTREAM_
#include <fstream>
#endif

#ifndef _SBL_GT_MORSE_THEORY_BASED_WATERSHED_TRANSFORM_HPP_
#include <SBL/GT/Morse_theory_based_watershed_transform.hpp>
#endif

#ifndef _SBL_MODULES_MODULE_BASE_HPP_
#include <SBL/Modules/Module_base.hpp>
#endif

#ifndef _SBL_IO_DISCONNECTIVITY_FOREST_EMBEDDER_HPP_
#include <SBL/IO/Disconnectivity_forest_embedder.hpp>
#endif

#ifndef _SBL_IO_DISCONNECTIVITY_FOREST_DRAWER_EPS_HPP_
#include <SBL/IO/Disconnectivity_forest_drawer_eps.hpp>
#endif

#ifndef _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#define _BOOST_ARCHIVE_XML_OARCHIVE_HPP_
#include <boost/archive/xml_oarchive.hpp>
#endif

#ifndef _BOOST_SERIALIZATION_LIST_HPP_
#define _BOOST_SERIALIZATION_LIST_HPP_
#include <boost/serialization/list.hpp>
#endif

namespace SBL
{
  
  namespace Modules
  {
    
    //List of classes
    template <class ModuleInput, class ModuleTraits, bool MaximumTag> class T_Morse_theory_based_watershed_transform_module;


    /**
       \addPackageComponent{Morse_theory_based_watershed_transform, T_Morse_theory_based_watershed_transform_module,    
       Generic manager for reading arguments of the program and run the calculations,

       \tparam ModuleTraits Model of a traits class
       defining the types used in the manager (see
       T_Conformational_clustering_traits).

       \tparam ModuleInput should define get_graph
       }
    */
    template <class ModuleInput, class ModuleTraits, bool MaximumTag = false>
    class T_Morse_theory_based_watershed_transform_module : public SBL::Modules::Module_base
    {

      //Types

    public:

      typedef T_Morse_theory_based_watershed_transform_module<ModuleInput, ModuleTraits, MaximumTag>  Self;

      typedef SBL::Modules::Module_base                                Base;

      typedef typename ModuleTraits::Elevated_graph_traits             Elevated_graph_traits;

      typedef typename Elevated_graph_traits::Graph                    Graph;

      typedef typename Elevated_graph_traits::Elevated_graph_function::FT FT;

      typedef SBL::GT::T_Morse_theory_based_watershed_transform_for_minima
      <Elevated_graph_traits>                                          Watershed_transform_minima;

      typedef SBL::GT::T_Morse_theory_based_watershed_transform_for_maxima
      <Elevated_graph_traits>                                          Watershed_transform_maxima;

    private:

      typedef boost::graph_traits<Graph>                               Graph_traits;

      typedef typename Graph_traits::vertex_descriptor                 Vertex;

      typedef typename Watershed_transform_minima::Disconnectivity_forest_traits Disconnectivity_forest_traits;

      typedef boost::adjacency_list<boost::vecS, boost::vecS, boost::bidirectionalS, double>Active_graph;

      typedef SBL::IO::T_Disconnectivity_forest_embedder<Active_graph>                      Embedder;

      typedef SBL::IO::T_Disconnectivity_forest_drawer_eps<Active_graph, Embedder>          Drawer;

      //! \name Attributes
      //! @{

    private:

      //! Tag to know if we use the levelset or not.
      bool                                            m_use_levelset;

      //! Levelset for which we stop the algorithm.
      double                                          m_levelset;

      //! Threshold of persistence used for smoothing the clustering.
      double                                          m_persistence_threshold;
      //! The watershed transform engine for persistence.
      Watershed_transform_minima                      m_watershed_transform_minima;
  
      //! The watershed transform engine for clustering.
      Watershed_transform_maxima                      m_watershed_transform_maxima;

      Active_graph                                   m_active_forest;

      std::vector<Vertex>                             m_active_vertices_map;

      //! Tag to know if the program has to be interactive, i.e the user can interactively set the persistence threshold.
      bool                                            m_interactive;

      //! Tag to know if the pseudo-gradient in the nearest neighbors graph has to be normalized or not.
      bool                                            m_normalized_gradient;

      bool                                            m_no_popup;

      double                                          m_delta_height;


      unsigned                                        m_show_trees;

      bool                                            m_report_full_basins;

      bool                                            m_show_vertex_names;

  
      //! @}
      //! \name Constructors / Destructors
      //! @{
    
    public:

      inline T_Morse_theory_based_watershed_transform_module(void);

      inline Watershed_transform_minima& get_watershed_transform_for_minima(void);

      inline Watershed_transform_maxima& get_watershed_transform_for_maxima(void);

      //! @}
      //! \name Requirements
      //! @{
    
    public:

      //! Check that the input options' values are coherent.
      virtual bool check_options(std::string& message)const;

      //! run the model following the input options.
      virtual void run(Module_input& input, bool verbose = true, std::ostream& out = std::cout);

      virtual std::string get_output_prefix(void)const;

      //! Report high-level statistics on the module.
      virtual void statistics(std::ostream& out);

      //! Report the output and statistics in output files.
      virtual void report(const std::string& prefix);

      //! @}
      //! \name Internal
      //! @{

    private:

      inline void do_interactive_persistence(double persistence, std::ostream& out);

      inline void do_interactive_levelset(double levelset, std::ostream& out);

      inline void do_interactive_delta(double delta, std::ostream& out);

      inline void do_interactive_nb_trees(unsigned nb_trees, std::ostream& out);

      template <class InputIterator>
      inline void do_interactive_selected_vertices(InputIterator begin, InputIterator end, std::ostream& out);

      inline void update_active_graph(void);

      //! Update from a range of vertices (show only the trees containing the input vertices)
      template <class InputIterator>
      inline void update_active_graph(InputIterator begin, InputIterator end);

      inline unsigned get_number_of_leaves(void)const;

      inline unsigned get_number_of_roots(void)const;

      inline unsigned get_internal_path_length(void)const;

      inline unsigned get_external_path_length(void)const;

      //! @}
      //! \name Output
      //! @{

    private:

      //! Print the persistence diagram into a txt file, and run gnuplot for drawing it.
      inline void show_persistence_diagram(const std::string& prefix, bool show);

      inline void show_disconnectivity_forest(const std::string& prefix, bool show);

      //! @}

    };//end class T_Morse_theory_based_watershed_transform_module

    //Implementation

    template <class ModuleInput, class ModuleTraits, bool MaximumTag>
    T_Morse_theory_based_watershed_transform_module<ModuleInput, ModuleTraits, MaximumTag>::
    T_Morse_theory_based_watershed_transform_module(void)
      : Base(MaximumTag ? "Watershed Transform for Maxima" : "Watershed Transform for Minima"),
	m_use_levelset(false),
	m_levelset(0),
	m_persistence_threshold(-1),
	m_watershed_transform_minima(),
	m_watershed_transform_maxima(),
	m_interactive(false),
	m_no_popup(false),
	m_normalized_gradient(false),
	m_delta_height(-1),
	m_report_full_basins(false),
	m_show_trees(0),
	m_show_vertex_names(false)
    {
      Base::get_options()->add_options()
	("use-levelset", boost::program_options::value<bool>(&this->m_use_levelset)->default_value(false)->implicit_value(true),"Use a levelset for stopping the algorithm.")
	("levelset", boost::program_options::value<double>(&this->m_levelset)->default_value(0),"Levelset from which we stop the algorithm (default is 0).")
	("persistence-threshold", boost::program_options::value<double>(&this->m_persistence_threshold)->default_value(-1),"Persistence threshold (default -1, i.e no persistence).")
	("normalized-gradient", boost::program_options::value<bool>(&this->m_normalized_gradient)->default_value(false)->implicit_value(true),"Gradient vector field of the height function estimated by the normalized gradient.")
	("interactive", boost::program_options::value<bool>(&this->m_interactive)->default_value(false)->implicit_value(true),"Interactive tunning of the persistence threshold.")
	("no-popup", boost::program_options::value<bool>(&this->m_no_popup)->default_value(false)->implicit_value(true),"Prevent the graphical active of the persistence diagram and the disconnectivity forest.")
	("delta-height", boost::program_options::value<double>(&this->m_delta_height)->default_value(-1),"Club the saddles located in the height slice when drawing the disconnectivity forest.")
	("show-trees", boost::program_options::value<unsigned>(&this->m_show_trees)->default_value(0),"Show only the n trees with the largest number of leaves in the disconnecitivty forest (default: show the whole forest).")
	("show-vertices", boost::program_options::value<bool>(&this->m_show_vertex_names)->default_value(false)->implicit_value(true),"Show the vertices number when displaying the disconnectivity forest.")
	("split-basins", boost::program_options::value<bool>(&this->m_report_full_basins)->default_value(false)->implicit_value(true),"Report each persistent basin into a separate plain text file (default is: a single serialized xml file).");
    }

    template <class ModuleInput, class ModuleTraits, bool MaximumTag>
    typename T_Morse_theory_based_watershed_transform_module<ModuleInput, ModuleTraits, MaximumTag>::Watershed_transform_minima& 
    T_Morse_theory_based_watershed_transform_module<ModuleInput, ModuleTraits, MaximumTag>::
    get_watershed_transform_for_minima(void)
    {
      return this->m_watershed_transform_minima;
    }

    template <class ModuleInput, class ModuleTraits, bool MaximumTag>
    typename T_Morse_theory_based_watershed_transform_module<ModuleInput, ModuleTraits, MaximumTag>::Watershed_transform_maxima& 
    T_Morse_theory_based_watershed_transform_module<ModuleInput, ModuleTraits, MaximumTag>::
    get_watershed_transform_for_maxima(void)
    {
      return this->m_watershed_transform_maxima;
    }

    template <class ModuleInput, class ModuleTraits, bool MaximumTag>
    bool T_Morse_theory_based_watershed_transform_module<ModuleInput, ModuleTraits, MaximumTag>::
    check_options(std::string& message)const
    {
      return true;
    }

    template <class ModuleInput, class ModuleTraits, bool MaximumTag>
    std::string T_Morse_theory_based_watershed_transform_module<ModuleInput, ModuleTraits, MaximumTag>::
    get_output_prefix(void)const
    {
      std::string prefix = "";
      
      if(this->m_use_levelset)
	{
	  std::ostringstream threshold_oss;
	  threshold_oss << this->m_levelset;
	  std::string threshold = threshold_oss.str();
	  int i = threshold.find_first_of('.');
	  if(i != std::string::npos)
	    threshold = threshold.replace(i, 1, "_dot_");
	  prefix += "_levelset_" + threshold + "_";
	}
      
      if(this->m_persistence_threshold >= 0)
	{
	  std::ostringstream threshold_oss;
	  threshold_oss << this->m_persistence_threshold;
	  std::string threshold = threshold_oss.str();
	  int i = threshold.find_first_of('.');
	  if(i != std::string::npos)
	    threshold = threshold.replace(i, 1, "_dot_");
	  prefix += "_persistence_" + threshold + "_";
	}
      
      if(this->m_delta_height >= 0)
	{
	  std::ostringstream threshold_oss;
	  threshold_oss << this->m_delta_height;
	  std::string threshold = threshold_oss.str();
	  int i = threshold.find_first_of('.');
	  if(i != std::string::npos)
	    threshold = threshold.replace(i, 1, "_dot_");
	  prefix += "_delta_" + threshold + "_";
	}
      if(this->m_normalized_gradient)
	prefix += "_normalized_gradient_";
      
      return prefix;
    }

    template <class ModuleInput, class ModuleTraits, bool MaximumTag>
    void T_Morse_theory_based_watershed_transform_module<ModuleInput, ModuleTraits, MaximumTag>::
    run(Module_input& input, bool verbose, std::ostream& out)
    {
      ModuleInput& input_spe = (ModuleInput&)input;

      // input_spe.elevating_function->set_is_normalized(this->m_normalized_gradient);
      if(MaximumTag)
	{
	  this->m_watershed_transform_maxima.update_persistence_threshold(this->m_persistence_threshold);
	  this->m_watershed_transform_maxima.build(input_spe.get_graph());
	}
      else
	{
	  this->m_watershed_transform_minima.update_persistence_threshold(this->m_persistence_threshold);
	  this->m_watershed_transform_minima.build(input_spe.get_graph());
	}

      bool end_interactive = false;
      if(this->m_interactive)
	do
	  {
	    out << "Please, select an option (q: quit, p <value>: persistence, l <value>: levelset, d <value>: delta-height, t <N>: nb trees, v <V1, ...>: selected vertices): ";
	    try
	      {
		std::string input_str;
		std::cin >> input_str;
		if(input_str.compare("q") == 0)
		  {
		    end_interactive = true;
		    continue;
		  }
		else if(input_str.compare("p") == 0)
		  {
		    double persistence;
		    std::cin >> persistence;
		    this->do_interactive_persistence(persistence, out);
		  }
		else if(input_str.compare("l") == 0)
		  {
		    double levelset;
		    std::cin >> levelset;
		    this->do_interactive_levelset(levelset, out);
		  }
		else if(input_str.compare("d") == 0)
		  {
		    double delta;
		    std::cin >> delta;
		    this->do_interactive_delta(delta, out);
		  }
		else if(input_str.compare("t") == 0)
		  {
		    unsigned nb_trees;
		    std::cin >> nb_trees;
		    this->do_interactive_nb_trees(nb_trees, out);
		  }
		else if(input_str.compare("v") == 0)
		  {
		    std::vector<unsigned> vertices;
		    std::string line;
		    std::getline(std::cin, line);
		    std::istringstream iss(line);
		    std::copy(std::istream_iterator<unsigned>(iss),
			      std::istream_iterator<unsigned>(),
			      std::back_inserter(vertices));
		    
		    this->do_interactive_selected_vertices(vertices.begin(), vertices.end(), out);
		  }
	      }
	    catch(std::exception e)
	      {
		std::cerr << "Warning: bad input" << std::endl;
	      }
	  }
	while(!end_interactive);
      else
	this->update_active_graph();
    }

    template <class ModuleInput, class ModuleTraits, bool MaximumTag>
    void T_Morse_theory_based_watershed_transform_module<ModuleInput, ModuleTraits, MaximumTag>::
    do_interactive_persistence(double persistence, std::ostream& out)
    {	
      this->m_persistence_threshold = persistence;
      if(MaximumTag)
	{
	  this->m_watershed_transform_maxima.update_persistence_threshold(this->m_persistence_threshold);
	  this->update_active_graph();
	  unsigned n = this->get_number_of_leaves();
	  out << "Number of maxima: " << n << std::endl;
	}
      else
	{
	  this->m_watershed_transform_minima.update_persistence_threshold(this->m_persistence_threshold);
	  this->update_active_graph();
	  unsigned n = this->get_number_of_leaves();
	  out << "Number of minima: " << n << std::endl;
	}
      unsigned n = this->get_number_of_roots();
      out << "Number of trees: " << n << std::endl;
      if(!this->m_no_popup)
	{
	  this->show_persistence_diagram("tmp", true);
	  this->show_disconnectivity_forest("tmp", true);
	}
    }

    template <class ModuleInput, class ModuleTraits, bool MaximumTag>
    void T_Morse_theory_based_watershed_transform_module<ModuleInput, ModuleTraits, MaximumTag>::
    do_interactive_levelset(double levelset, std::ostream& out)
    {	
      this->m_use_levelset = true;
      this->m_levelset = levelset;
      this->update_active_graph();
      unsigned n = this->get_number_of_leaves();
      if(MaximumTag)
	out << "Number of maxima: " << n << std::endl;
      else
	out << "Number of minima: " << n << std::endl;
      n = this->get_number_of_roots();
      out << "Number of trees: " << n << std::endl;

      if(!this->m_no_popup)
	{
	  this->show_persistence_diagram("tmp", true);
	  this->show_disconnectivity_forest("tmp", true);
	}
    }

    template <class ModuleInput, class ModuleTraits, bool MaximumTag>
    void T_Morse_theory_based_watershed_transform_module<ModuleInput, ModuleTraits, MaximumTag>::
    do_interactive_delta(double delta, std::ostream& out)
    {	
      this->m_delta_height = delta;
      this->update_active_graph();
      unsigned n = this->get_number_of_leaves();
      if(MaximumTag)
	out << "Number of maxima: " << n << std::endl;
      else
	out << "Number of minima: " << n << std::endl;
      n = this->get_number_of_roots();
      out << "Number of trees: " << n << std::endl;

      if(!this->m_no_popup)
	{
	  this->show_persistence_diagram("tmp", true);
	  this->show_disconnectivity_forest("tmp", true);
	}
    }

    template <class ModuleInput, class ModuleTraits, bool MaximumTag>
    template <class InputIterator>
    void T_Morse_theory_based_watershed_transform_module<ModuleInput, ModuleTraits, MaximumTag>::
    do_interactive_selected_vertices(InputIterator begin, InputIterator end, std::ostream& out)
    {	
      this->update_active_graph(begin, end);
      unsigned n = this->get_number_of_leaves();
      if(MaximumTag)
	out << "Number of maxima: " << n << std::endl;
      else
	out << "Number of minima: " << n << std::endl;
      n = this->get_number_of_roots();
      out << "Number of trees: " << n << std::endl;

      if(!this->m_no_popup)
	{
	  this->show_persistence_diagram("tmp", true);
	  this->show_disconnectivity_forest("tmp", true);
	}
    }

    template <class ModuleInput, class ModuleTraits, bool MaximumTag>
    void T_Morse_theory_based_watershed_transform_module<ModuleInput, ModuleTraits, MaximumTag>::
    do_interactive_nb_trees(unsigned nb_trees, std::ostream& out)
    {	
      this->m_show_trees = nb_trees;
      this->update_active_graph();
      unsigned n = this->get_number_of_leaves();
      if(MaximumTag)
	out << "Number of maxima: " << n << std::endl;
      else
	out << "Number of minima: " << n << std::endl;
      n = this->get_number_of_roots();
      out << "Number of trees: " << n << std::endl;

      if(!this->m_no_popup)
	{
	  this->show_persistence_diagram("tmp", true);
	  this->show_disconnectivity_forest("tmp", true);
	}
    }
    
    template <class ModuleInput, class ModuleTraits, bool MaximumTag>
    unsigned
    T_Morse_theory_based_watershed_transform_module<ModuleInput, ModuleTraits, MaximumTag>::
    get_number_of_leaves(void)const
    {
      unsigned n = 0;
      for(typename boost::graph_traits<Active_graph>::vertex_iterator it = boost::vertices(this->m_active_forest).first;
	  it != boost::vertices(this->m_active_forest).second; it++)
	if(boost::out_degree(*it, this->m_active_forest) == 0)
	  n++;
      return n;
    }
    
    template <class ModuleInput, class ModuleTraits, bool MaximumTag>
    unsigned
    T_Morse_theory_based_watershed_transform_module<ModuleInput, ModuleTraits, MaximumTag>::
    get_number_of_roots(void)const
    {
      unsigned n = 0;
      for(typename boost::graph_traits<Active_graph>::vertex_iterator it = boost::vertices(this->m_active_forest).first;
	  it != boost::vertices(this->m_active_forest).second; it++)
	if(boost::in_degree(*it, this->m_active_forest) == 0)
	  n++;
      return n;
    }
    
    template <class ModuleInput, class ModuleTraits, bool MaximumTag>
    unsigned
    T_Morse_theory_based_watershed_transform_module<ModuleInput, ModuleTraits, MaximumTag>::
    get_internal_path_length(void)const
    {
      std::vector<unsigned> vertices_depth(boost::num_vertices(this->m_active_forest), 0);
      std::stack<typename boost::graph_traits<Active_graph>::vertex_descriptor> vertices;
      for(typename boost::graph_traits<Active_graph>::vertex_iterator it = boost::vertices(this->m_active_forest).first;
	  it != boost::vertices(this->m_active_forest).second; it++)
	if(boost::in_degree(*it, this->m_active_forest) == 0)
	  vertices.push(*it);

      while(!vertices.empty())
	{
	  typename boost::graph_traits<Active_graph>::vertex_descriptor v = vertices.top();
	  vertices.pop();
	  for(typename boost::graph_traits<Active_graph>::out_edge_iterator it = boost::out_edges(v, this->m_active_forest).first;
	      it != boost::out_edges(v, this->m_active_forest).second; it++)
	    if(boost::out_degree(boost::target(*it, this->m_active_forest), this->m_active_forest) > 0)
	      {
		vertices.push(boost::target(*it, this->m_active_forest));
		vertices_depth[boost::target(*it, this->m_active_forest)] = vertices_depth[v] + 1;
	      }
	}

      unsigned n = 0;
      for(unsigned i = 0; i < vertices_depth.size(); i++)
	n += vertices_depth[i];
      return n;
    }
    
    template <class ModuleInput, class ModuleTraits, bool MaximumTag>
    unsigned
    T_Morse_theory_based_watershed_transform_module<ModuleInput, ModuleTraits, MaximumTag>::
    get_external_path_length(void)const
    {
      unsigned n = this->get_internal_path_length();
      for(typename boost::graph_traits<Active_graph>::vertex_iterator it = boost::vertices(this->m_active_forest).first;
	  it != boost::vertices(this->m_active_forest).second; it++)
	if(boost::out_degree(*it, this->m_active_forest) > 0)
	  n += 2;
      return n;
    }

    template <class ModuleInput, class ModuleTraits, bool MaximumTag>
    template <class InputIterator>
    void
    T_Morse_theory_based_watershed_transform_module<ModuleInput, ModuleTraits, MaximumTag>::
    update_active_graph(InputIterator begin, InputIterator end)
    {
      this->m_active_forest.clear();
      this->m_active_vertices_map.clear();

      Active_graph F_tmp;
      std::vector<Vertex> vertices_map_tmp;
      typename Disconnectivity_forest_traits::Graph* forest;
      if(MaximumTag)
	forest = &this->m_watershed_transform_maxima.get_disconnectivity_forest();
      else
	forest = &this->m_watershed_transform_minima.get_disconnectivity_forest();

      Disconnectivity_forest_traits::copy(*forest, F_tmp, this->m_delta_height, std::back_inserter(vertices_map_tmp));
      SBL::CADS::Union_find_default union_find;
      std::map<Vertex, typename boost::graph_traits<Active_graph>::vertex_descriptor> to_active_vertex_map;
      //initialize the union find engine
      for(typename boost::graph_traits<Active_graph>::vertex_iterator it = boost::vertices(F_tmp).first; it != boost::vertices(F_tmp).second; it++)
	{
	  union_find.make_set();
	  to_active_vertex_map.insert(std::make_pair(Disconnectivity_forest_traits::get_data(vertices_map_tmp[*it], *forest).front(),
						     *it));
	}
      //union below or above levelset
      for(typename boost::graph_traits<Active_graph>::edge_iterator it = boost::edges(F_tmp).first; it != boost::edges(F_tmp).second; it++)
	if(MaximumTag)
	  {
	    if(!this->m_use_levelset ||  (F_tmp[boost::source(*it, F_tmp)] >= this->m_levelset &&
					  F_tmp[boost::target(*it, F_tmp)] >= this->m_levelset))
	      union_find.union_sets(union_find[boost::source(*it, F_tmp)], union_find[boost::target(*it, F_tmp)]);
	  }
	else
	  {
	    if(!this->m_use_levelset ||  (F_tmp[boost::source(*it, F_tmp)] <= this->m_levelset &&
					  F_tmp[boost::target(*it, F_tmp)] <= this->m_levelset))
	      union_find.union_sets(union_find[boost::source(*it, F_tmp)], union_find[boost::target(*it, F_tmp)]);
	  }

      std::map<typename boost::graph_traits<Active_graph>::vertex_descriptor,
	       typename boost::graph_traits<Active_graph>::vertex_descriptor> tmp_to_final;
      std::set<typename boost::graph_traits<Active_graph>::vertex_descriptor> visited_leaders;
      for(InputIterator it = begin; it != end; it++)
	{
	  if(to_active_vertex_map.find(*it) == to_active_vertex_map.end())
	    continue;
	  typename boost::graph_traits<Active_graph>::vertex_descriptor v = to_active_vertex_map[*it];
	  typename boost::graph_traits<Active_graph>::vertex_descriptor v_leader = union_find.find_set(union_find[v])->get_union_find_index();
	  if(visited_leaders.find(v_leader) != visited_leaders.end())
	    continue;
	  visited_leaders.insert(v_leader);
	  for(typename SBL::CADS::Union_find_default::Independent_set_iterator jt = union_find.independent_set_begin(union_find[v_leader]);
	      jt != union_find.independent_set_end(union_find[v_leader]); jt++)
	    {
	      tmp_to_final.insert(std::make_pair((*jt)->get_union_find_index(),
						 boost::add_vertex(F_tmp[(*jt)->get_union_find_index()], this->m_active_forest)));
	      this->m_active_vertices_map.push_back(vertices_map_tmp[(*jt)->get_union_find_index()]);
	    }
	}
      for(typename boost::graph_traits<Active_graph>::edge_iterator it = boost::edges(F_tmp).first; it != boost::edges(F_tmp).second; it++)
	if(tmp_to_final.find(boost::source(*it, F_tmp)) != tmp_to_final.end() && 
	   tmp_to_final.find(boost::target(*it, F_tmp)) != tmp_to_final.end())
	  boost::add_edge(tmp_to_final[boost::source(*it, F_tmp)], tmp_to_final[boost::target(*it, F_tmp)], this->m_active_forest);
	        
    }

    template <class ModuleInput, class ModuleTraits, bool MaximumTag>
    void
    T_Morse_theory_based_watershed_transform_module<ModuleInput, ModuleTraits, MaximumTag>::
    update_active_graph(void)
    {
      this->m_active_forest.clear();
      this->m_active_vertices_map.clear();

      Active_graph F_tmp;
      std::vector<Vertex> vertices_map_tmp;
      typename Disconnectivity_forest_traits::Graph* forest;
      if(MaximumTag)
	forest = &this->m_watershed_transform_maxima.get_disconnectivity_forest();
      else
	forest = &this->m_watershed_transform_minima.get_disconnectivity_forest();

      Disconnectivity_forest_traits::copy(*forest, F_tmp, this->m_delta_height, std::back_inserter(vertices_map_tmp));
      SBL::CADS::Union_find_default union_find;
      //initialize the union find engine
      for(typename boost::graph_traits<Active_graph>::vertex_iterator it = boost::vertices(F_tmp).first; it != boost::vertices(F_tmp).second; it++)
	union_find.make_set();
      //union below or above levelset
      for(typename boost::graph_traits<Active_graph>::edge_iterator it = boost::edges(F_tmp).first; it != boost::edges(F_tmp).second; it++)
	if(MaximumTag)
	  {
	    if(!this->m_use_levelset ||  (F_tmp[boost::source(*it, F_tmp)] >= this->m_levelset &&
					  F_tmp[boost::target(*it, F_tmp)] >= this->m_levelset))
	      union_find.union_sets(union_find[boost::source(*it, F_tmp)], union_find[boost::target(*it, F_tmp)]);
	  }
	else
	  {
	    if(!this->m_use_levelset ||  (F_tmp[boost::source(*it, F_tmp)] <= this->m_levelset &&
					  F_tmp[boost::target(*it, F_tmp)] <= this->m_levelset))
	      union_find.union_sets(union_find[boost::source(*it, F_tmp)], union_find[boost::target(*it, F_tmp)]);
	  }
      //sort the cc by increasing size
      std::multimap<unsigned, Vertex> size_to_cc;
      for(typename SBL::CADS::Union_find_default::Leaders_iterator it = union_find.leaders_begin(); it != union_find.leaders_end(); it++)
	if(MaximumTag)
	  {
	    if(!this->m_use_levelset ||  F_tmp[(*it)->get_union_find_index()] >= this->m_levelset)
	      size_to_cc.insert(std::make_pair(union_find.get_size_of_independent_set(*it), (*it)->get_union_find_index()));
	  }
	else
	  {
	    if(!this->m_use_levelset ||  F_tmp[(*it)->get_union_find_index()] <= this->m_levelset)
	      size_to_cc.insert(std::make_pair(union_find.get_size_of_independent_set(*it), (*it)->get_union_find_index()));
	  }      
          

      unsigned n = 0;
      std::map<Vertex, Vertex> tmp_to_final;
      for(typename std::multimap<unsigned, Vertex>::const_reverse_iterator it = size_to_cc.rbegin();
	  it != size_to_cc.rend() && (this->m_show_trees <= 0 || n < this->m_show_trees); it++, n++)
	for(typename SBL::CADS::Union_find_default::Independent_set_iterator jt = union_find.independent_set_begin(union_find[(*it).second]);
	    jt != union_find.independent_set_end(union_find[(*it).second]); jt++)
	  {
	    tmp_to_final.insert(std::make_pair((*jt)->get_union_find_index(),
					       boost::add_vertex(F_tmp[(*jt)->get_union_find_index()], this->m_active_forest)));
	    this->m_active_vertices_map.push_back(vertices_map_tmp[(*jt)->get_union_find_index()]);
	  }

      for(typename boost::graph_traits<Active_graph>::edge_iterator it = boost::edges(F_tmp).first; it != boost::edges(F_tmp).second; it++)
	if(tmp_to_final.find(boost::source(*it, F_tmp)) != tmp_to_final.end() && 
	   tmp_to_final.find(boost::target(*it, F_tmp)) != tmp_to_final.end())
	  boost::add_edge(tmp_to_final[boost::source(*it, F_tmp)], tmp_to_final[boost::target(*it, F_tmp)], this->m_active_forest);
	        
    }

    template <class ModuleInput, class ModuleTraits, bool MaximumTag>
    void T_Morse_theory_based_watershed_transform_module<ModuleInput, ModuleTraits, MaximumTag>::
    show_disconnectivity_forest(const std::string& prefix, bool show)
    {
      typename Disconnectivity_forest_traits::Graph* forest;
      if(MaximumTag)
	forest = &this->m_watershed_transform_maxima.get_disconnectivity_forest();
      else
	forest = &this->m_watershed_transform_minima.get_disconnectivity_forest();

      std::string out_filename = prefix + "_disconnectivity_forest";
      std::ofstream out((out_filename + ".eps").c_str());
      Embedder embedder(this->m_active_forest);
      Drawer drawer(embedder, out);
      
      for(typename boost::graph_traits<Active_graph>::edge_iterator it = boost::edges(this->m_active_forest).first; it != boost::edges(this->m_active_forest).second; it++)
	drawer(boost::source(*it, this->m_active_forest), boost::target(*it, this->m_active_forest), this->m_active_forest);

      if(this->m_show_vertex_names)
	for(typename boost::graph_traits<Active_graph>::vertex_iterator it = boost::vertices(this->m_active_forest).first; it != boost::vertices(this->m_active_forest).second; it++)
	  {
	    std::ostringstream name;
	    if(MaximumTag)
	      name << Disconnectivity_forest_traits::get_data(this->m_active_vertices_map[*it], *forest).front();
	    else
	      name << Disconnectivity_forest_traits::get_data(this->m_active_vertices_map[*it], *forest).front();
	    drawer.draw_name(*it, name.str());
	  }

    
      out.close();

	

      if(show)
	{
	  std::string cmd = "ps2pdf " + out_filename + ".eps; xpdf " + out_filename +  ".pdf&" ;
	  std::system(cmd.c_str());
	}
    }

    template <class ModuleInput, class ModuleTraits, bool MaximumTag>
    void
    T_Morse_theory_based_watershed_transform_module<ModuleInput, ModuleTraits, MaximumTag>::
    show_persistence_diagram(const std::string& prefix, bool show)
    {
      std::vector<std::pair<double, double> > intervals;
      for(typename boost::graph_traits<Active_graph>::vertex_iterator it = boost::vertices(this->m_active_forest).first; it != boost::vertices(this->m_active_forest).second; it++)
	if(boost::out_degree(*it, this->m_active_forest) == 0)
	  {
	    FT persistence;
	    if(MaximumTag)
	      persistence = Disconnectivity_forest_traits::get_persistence_of_leaf(this->m_active_vertices_map[*it],
										   this->m_watershed_transform_maxima.get_disconnectivity_forest());
	    else
	      persistence = Disconnectivity_forest_traits::get_persistence_of_leaf(this->m_active_vertices_map[*it],
										   this->m_watershed_transform_minima.get_disconnectivity_forest());
	    
	    if(std::numeric_limits<FT>::has_infinity)
	      {
		if(persistence == std::numeric_limits<FT>::infinity())
		  continue;
	      }
	    else
	      {
		if(persistence >= std::numeric_limits<FT>::max() || persistence <= std::numeric_limits<FT>::min())
		  continue;
	      }

	    if(MaximumTag)
	      intervals.push_back(std::make_pair(CGAL::to_double(this->m_active_forest[*it]), CGAL::to_double(this->m_active_forest[*it] - persistence)));
	    else
	      intervals.push_back(std::make_pair(CGAL::to_double(this->m_active_forest[*it]), CGAL::to_double(this->m_active_forest[*it] + persistence)));
	      
	  }

      if(intervals.size() < 2)
	return;
     
      std::string out_filename = prefix + "_persistence_diagram.txt";
      std::ofstream out(out_filename.c_str());
      for(unsigned i = 0; i < intervals.size(); i++)
	out << intervals[i].first << " " << intervals[i].second << std::endl;
      out.close();

      std::string out_filename_plot = prefix + "_persistence_diagram.plot";
      std::ofstream out_plot(out_filename_plot.c_str());
      if(show)
	{
	  out_plot << "set nokey" << std::endl;
	  out_plot << "set terminal pdf" << std::endl;
	  out_plot << "set output \"" << prefix << "_persistence_diagram.pdf\"" << std::endl;
	  out_plot << "plot \"" << out_filename << "\" notitle" << std::endl;
	  out_plot << "set terminal pdf" << std::endl;
	  out_plot << "set output \"" << prefix << "_persistence_diagram.pdf\"" << std::endl;
	  out_plot << "minr = GPVAL_DATA_X_MIN" << std::endl;
	  out_plot << "if(GPVAL_DATA_X_MIN > GPVAL_DATA_Y_MIN) minr = GPVAL_DATA_Y_MIN" << std::endl;
	  out_plot << "maxr = GPVAL_DATA_X_MAX" << std::endl;
	  out_plot << "if(GPVAL_DATA_X_MAX < GPVAL_DATA_Y_MAX) maxr = GPVAL_DATA_Y_MAX" << std::endl;
	  out_plot << "set xrange [minr - (maxr - minr)/100. : maxr + (maxr - minr)/100.]" << std::endl;
	  out_plot << "set yrange [minr - (maxr - minr)/100. : maxr + (maxr - minr)/100.]" << std::endl;
	  out_plot << "replot x with lines notitle" << std::endl;
	  out_plot.close();
	  std::string cmd = "gnuplot -persist '" + out_filename_plot + "'; xpdf " + prefix + "_persistence_diagram.pdf&";
	  std::system(cmd.c_str());
	}
      else
	{
	  out_plot << "set nokey" << std::endl;
	  out_plot << "set terminal pdf" << std::endl;
	  out_plot << "set output '/dev/null'" << std::endl;
	  out_plot << "plot \"" << out_filename << "\" notitle" << std::endl;
	  out_plot << "minr = GPVAL_DATA_X_MIN" << std::endl;
	  out_plot << "if(GPVAL_DATA_X_MIN > GPVAL_DATA_Y_MIN) minr = GPVAL_DATA_Y_MIN" << std::endl;
	  out_plot << "maxr = GPVAL_DATA_X_MAX" << std::endl;
	  out_plot << "if(GPVAL_DATA_X_MAX < GPVAL_DATA_Y_MAX) maxr = GPVAL_DATA_Y_MAX" << std::endl;
	  out_plot << "set xrange [minr - 10 : maxr + 10]" << std::endl;
	  out_plot << "set yrange [minr - 10 : maxr + 10]" << std::endl;	  
	  out_plot << "set terminal pdf" << std::endl;
	  out_plot << "set output \"" << prefix << "_persistence_diagram.pdf\"" << std::endl;
	  out_plot << "replot x with lines notitle" << std::endl;
	  out_plot.close();
	  std::string cmd = "gnuplot '" + out_filename_plot + "'" ;
	  std::system(cmd.c_str());
	}
    }


    template <class ModuleInput, class ModuleTraits, bool MaximumTag>
    void T_Morse_theory_based_watershed_transform_module<ModuleInput, ModuleTraits, MaximumTag>::
    statistics(std::ostream& out)
    {
      unsigned n = this->get_number_of_leaves();
      if(MaximumTag)
	out << "Number of maxima: " << n << std::endl;
      else
	out << "Number of minima: " << n << std::endl;
      n = this->get_number_of_roots();
      out << "Number of trees: " << n << std::endl;

      n = this->get_internal_path_length();
      out << "Internal Path Length: " << n << std::endl;
      n = this->get_external_path_length();
      out << "External Path Length: " << n << std::endl;
    }

    template <class ModuleInput, class ModuleTraits, bool MaximumTag>
    void T_Morse_theory_based_watershed_transform_module<ModuleInput, ModuleTraits, MaximumTag>::
    report(const std::string& prefix)
    {
      this->show_persistence_diagram(prefix, !this->m_no_popup);
      this->show_disconnectivity_forest(prefix, !this->m_no_popup);

      std::string filename_df = prefix + "_disconnectivity_forest.xml";
      std::ofstream out_df(filename_df.c_str());
      boost::archive::xml_oarchive* xml_df = new boost::archive::xml_oarchive(out_df);
      *xml_df << boost::serialization::make_nvp("forest", this->m_active_forest);
      delete xml_df;
      out_df.close();

      typename Disconnectivity_forest_traits::Graph* forest;
      if(MaximumTag)
	forest = &this->m_watershed_transform_maxima.get_disconnectivity_forest();
      else
	forest = &this->m_watershed_transform_minima.get_disconnectivity_forest();

      if(this->m_report_full_basins)
	{
	  for(typename boost::graph_traits<Active_graph>::vertex_iterator it = boost::vertices(this->m_active_forest).first; it != boost::vertices(this->m_active_forest).second; it++)
	    if(boost::out_degree(*it, this->m_active_forest) == 0)
	      {
		std::ostringstream filename;
		if(MaximumTag)
		  filename << prefix << "_basin_" << Disconnectivity_forest_traits::get_data(this->m_active_vertices_map[*it], *forest).front() << ".txt";
		else
		  filename << prefix << "_basin_" << Disconnectivity_forest_traits::get_data(this->m_active_vertices_map[*it], *forest).front() << ".txt";
		std::ofstream out(filename.str().c_str());
		std::vector<Vertex> basin;
		if(MaximumTag)
		  this->m_watershed_transform_maxima.get_basin_of(Disconnectivity_forest_traits::get_data(this->m_active_vertices_map[*it], *forest).front(), std::back_inserter(basin));
		else
		  this->m_watershed_transform_minima.get_basin_of(Disconnectivity_forest_traits::get_data(this->m_active_vertices_map[*it], *forest).front(), std::back_inserter(basin));
		for(unsigned j = 0; j < basin.size(); j++)
		  if(MaximumTag)
		    out << this->m_watershed_transform_maxima.get_graph()[basin[j]] << std::endl;
		  else
		    out << this->m_watershed_transform_minima.get_graph()[basin[j]] << std::endl;
		out.close();
	      }
	}
      else
	{
	  std::string filename = prefix + "_basins.xml";
	  std::ofstream out(filename.c_str());
	  boost::archive::xml_oarchive* xml = new boost::archive::xml_oarchive(out);
	  unsigned n = this->get_number_of_leaves();
	  *xml << boost::serialization::make_nvp("persistence_threshold", this->m_persistence_threshold);
	  *xml << boost::serialization::make_nvp("number_of_basins", n);
	  unsigned nb_basins = 0;
	  for(typename boost::graph_traits<Active_graph>::vertex_iterator it = boost::vertices(this->m_active_forest).first; it != boost::vertices(this->m_active_forest).second; it++)
	    if(boost::out_degree(*it, this->m_active_forest) == 0)
	      {
		std::list<Vertex> basin;
		if(MaximumTag)
		  this->m_watershed_transform_maxima.get_basin_of(Disconnectivity_forest_traits::get_data(this->m_active_vertices_map[*it], *forest).front(), std::back_inserter(basin));
		else
		  this->m_watershed_transform_minima.get_basin_of(Disconnectivity_forest_traits::get_data(this->m_active_vertices_map[*it], *forest).front(), std::back_inserter(basin));
		nb_basins += basin.size();
		*xml << boost::serialization::make_nvp("basin", basin);
	      }
	  std::cout << "Number of points in basins: " << nb_basins << std::endl;
	  delete xml;
	  out.close();
	}

      std::multimap<FT, Vertex> persistences;
      for(typename boost::graph_traits<Active_graph>::vertex_iterator it = boost::vertices(this->m_active_forest).first; it != boost::vertices(this->m_active_forest).second; it++)
	if(boost::out_degree(*it, this->m_active_forest) == 0)
	  {
	    if(MaximumTag)
	      persistences.insert(std::make_pair(Disconnectivity_forest_traits::get_persistence_of_leaf(this->m_active_vertices_map[*it], *forest),
						 Disconnectivity_forest_traits::get_data(this->m_active_vertices_map[*it], *forest).front()));
	    else
	      persistences.insert(std::make_pair(Disconnectivity_forest_traits::get_persistence_of_leaf(this->m_active_vertices_map[*it], *forest),
						 Disconnectivity_forest_traits::get_data(this->m_active_vertices_map[*it], *forest).front()));
	  }

      std::string filename = prefix + "_persistences.txt";
      std::ofstream out(filename.c_str());
      for(typename std::multimap<FT, Vertex>::const_reverse_iterator it = persistences.rbegin(); it != persistences.rend(); it++)
	out << (*it).second << " " << (*it).first << std::endl;
      out.close();
    }

  }//end Modules

}//end SBL
  

#endif
