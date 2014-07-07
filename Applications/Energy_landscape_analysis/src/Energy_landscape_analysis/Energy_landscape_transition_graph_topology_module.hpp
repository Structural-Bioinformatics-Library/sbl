#ifndef _SBL_MODULES_ENERGY_LANDSCAPE_TRANSITION_GRAPH_TOPOLOGY_MODULE_HPP_
#define _SBL_MODULES_ENERGY_LANDSCAPE_TRANSITION_GRAPH_TOPOLOGY_MODULE_HPP_

#include <SBL/Modules/Module_base.hpp>

#include <SBL/GT/Betti_numbers_1.hpp>

#include <boost/graph/connected_components.hpp>

#include <SBL/Models/Sample_manipulators.hpp>

namespace SBL
{
  namespace Modules
  {


    template <class TransitionGraphTraits1, class TransitionGraphTraits2>
    class T_Transition_graph_swap
    {
    public:
      inline void operator()(typename TransitionGraphTraits1::Graph& G1, 
			     typename TransitionGraphTraits2::Graph& G2)const
      {
	std::map<typename TransitionGraphTraits1::Minimum, 
		 typename TransitionGraphTraits2::Minimum> mins_map;

	for(typename TransitionGraphTraits1::Minima_iterator 
	      it = TransitionGraphTraits1::minima(G1).first;
	    it != TransitionGraphTraits1::minima(G1).second; it++)
	  {
	    typename TransitionGraphTraits2::Minimum min;
	    if(TransitionGraphTraits1::has_sample(G1, *it))
	      min = TransitionGraphTraits2::add_minimum(G1[*it], G2);
	    else
	      min = TransitionGraphTraits2::add_minimum(G2);
	  
	    mins_map.insert(std::make_pair(*it, min));
	    TransitionGraphTraits2::set_weight(G2, min, TransitionGraphTraits1::get_weight(G1, *it));
	  }

	for(typename TransitionGraphTraits1::Transition_states_iterator 
	      it = TransitionGraphTraits1::transition_states(G1).first;
	    it != TransitionGraphTraits1::transition_states(G1).second; it++)
	  {
	    std::pair<typename TransitionGraphTraits1::Minimum, 
		      typename TransitionGraphTraits1::Minimum> 
	      minima = TransitionGraphTraits1::minima(*it, G1);
	    if(TransitionGraphTraits1::has_sample(G1, *it))
	      TransitionGraphTraits2::add_transition_state(mins_map[minima.first], mins_map[minima.second], G1[*it], G2);
	    else
	      TransitionGraphTraits2::add_transition_state(mins_map[minima.first], mins_map[minima.second], G2);
	  }
      
	G1.clear();
      }
    };//end struct T_Transition_graph_swap

    //List of classes
    template<class ModuleInput, class ModuleTraits>
    class T_Energy_landscape_transition_graph_topology_module;

    template<class ModuleInput, class ModuleTraits>
    class T_Energy_landscape_transition_graph_topology_module: public SBL::Modules::Module_base
    {

    public:

      typedef SBL::Modules::Module_base                                                Base;

      typedef typename ModuleTraits::Transition_graph_traits_bis                       Transition_graph_traits_bis;

      typedef typename ModuleTraits::Transition_graph_traits                           Transition_graph_traits;

      typedef typename ModuleTraits::Distance                                          Distance;
  
    private:

      typedef typename Transition_graph_traits::Graph                                  Transition_graph;

      typedef SBL::GT::T_Betti_numbers_1<Transition_graph>                             Get_Betti_numbers_1;

      typedef typename Get_Betti_numbers_1::result_type                                Betti_numbers_1;

      typedef typename Distance::FT                                                    FT;

      //Attributes

    private:

      Transition_graph             m_graph;
  
      Betti_numbers_1              m_betti_numbers_total;

      std::vector<unsigned>        m_nb_cycles_per_ccs;

      bool                         m_do_betti;

      FT                           m_min_dist;

      FT                           m_med_dist;

      FT                           m_max_dist;                    

    public:

      // Third, re-implement the required functions, which are virtual in the base class

      //Construction by initializing the Base class: there is no argument given to
      //the constructor of the base class, meaning that there is no command line option associated to this module
      inline T_Energy_landscape_transition_graph_topology_module(void);

      inline Transition_graph& get_graph(void) {return this->m_graph;}

      inline std::string get_output_prefix(void)const;

      //Reimplement the run method of the base class: the input argument has to be cast to the input type of this module.
      inline void run(SBL::Modules::Module_input& input, bool verbose, std::ostream& out);

      //Reimplement the statistics method of the base class
      inline void statistics(std::ostream& out);

    };//end T_Energy_landscape_transition_graph_topology_module

    //Implementation
  
    template<class ModuleInput, class ModuleTraits>
    T_Energy_landscape_transition_graph_topology_module<ModuleInput, ModuleTraits>::
    T_Energy_landscape_transition_graph_topology_module(void)  
      : Base("Transition Graph Topology and Paths"), 
	m_do_betti(false),
	m_min_dist(0),
	m_med_dist(0),
	m_max_dist(0)
    {
      Base::get_options()->add_options()
    ("Betti-numbers", boost::program_options::value<bool>(&this->m_do_betti), "Compute the Betti numbers of the input Transition Graph");
    }
    
    template<class ModuleInput, class ModuleTraits>
    std::string
    T_Energy_landscape_transition_graph_topology_module<ModuleInput, ModuleTraits>::
    get_output_prefix(void)const
    {
      if(this->m_do_betti)
	return "_transition_graph_Betti_numbers_";
      else
	return "";
    }    
  
    template<class ModuleInput, class ModuleTraits>
    void
    T_Energy_landscape_transition_graph_topology_module<ModuleInput, ModuleTraits>::
    run(SBL::Modules::Module_input& input, bool verbose, std::ostream& out)
    {
      this->m_nb_cycles_per_ccs.clear();
      this->m_min_dist = 0;
      this->m_med_dist = 0;
      this->m_max_dist = 0;

      T_Transition_graph_swap<Transition_graph_traits_bis, 
			      Transition_graph_traits> swaper;
      swaper(((ModuleInput&)input).get_transition_graph(), this->m_graph);

      if(!this->m_do_betti)
	return;

      //distances works
      std::vector<FT> distances;
      for(typename boost::graph_traits<Transition_graph>::edge_iterator it = boost::edges(this->m_graph).first; it != boost::edges(this->m_graph).second; it++)
	distances.push_back(Distance()(SBL::Models::get_sample(this->m_graph[boost::source(*it, this->m_graph)]), SBL::Models::get_sample(this->m_graph[boost::target(*it, this->m_graph)])));
      std::sort(distances.begin(), distances.end());
      assert(!distances.empty());
      this->m_min_dist = distances.front();
      this->m_med_dist = distances[distances.size()/2];
      this->m_max_dist = distances.back();
      

      //Betti works
      this->m_betti_numbers_total = Get_Betti_numbers_1()(this->m_graph);

      if(this->m_betti_numbers_total.get<0>() == 1)
	return;

      std::vector<int> components(boost::num_vertices(this->m_graph));
      boost::connected_components(this->m_graph, &components[0]);

      std::vector<Transition_graph> subgraphs(this->m_betti_numbers_total.get<0>());
      
      std::vector<int> map_vertex_to_subgraph(boost::num_vertices(this->m_graph), -1);
      for(unsigned i = 0; i < components.size(); i++)
	map_vertex_to_subgraph[i] = boost::add_vertex(subgraphs[components[i] ]);

      for(typename boost::graph_traits<Transition_graph>::edge_iterator it = boost::edges(this->m_graph).first; it != boost::edges(this->m_graph).second; it++)
	{
	  assert(map_vertex_to_subgraph[boost::source(*it, this->m_graph)] >= 0);
	  assert(map_vertex_to_subgraph[boost::target(*it, this->m_graph)] >= 0);
	  assert(components[boost::source(*it, this->m_graph)] == components[boost::target(*it, this->m_graph)]);
	  boost::add_edge(map_vertex_to_subgraph[boost::source(*it, this->m_graph)],
			  map_vertex_to_subgraph[boost::target(*it, this->m_graph)],
			  subgraphs[components[boost::source(*it, this->m_graph)] ]);
	}
	
      for(unsigned i = 0; i < components.size(); i++)
	{
	  Betti_numbers_1 betti = Get_Betti_numbers_1()(subgraphs[i]);
	  assert(betti.get<0>() == 1);
	  this->m_nb_cycles_per_ccs.push_back(betti.get<1>());
	}
    }
  
    template<class ModuleInput, class ModuleTraits>
    void
    T_Energy_landscape_transition_graph_topology_module<ModuleInput, ModuleTraits>::
    statistics(std::ostream& out)
    {
      if(!this->m_do_betti)
	return;
      
      out << "Transition Graph topology and paths statistics..." << std::endl;

      out << "Number of connected components: " << this->m_betti_numbers_total.get<0>();
      out << "Number of cycles: " << this->m_betti_numbers_total.get<1>();
      if(this->m_betti_numbers_total.get<0>() > 1)
	out << "Number of cycles per connected component:";
      for(unsigned i = 0; i < this->m_betti_numbers_total.get<0>(); i++)
	out << " " << this->m_nb_cycles_per_ccs[i];
      out << std::endl;


      out << "Distances between samples (min / median / max): " << this->m_min_dist << " "  << this->m_med_dist << " "  << this->m_max_dist << std::endl;
    }

    
  }//end namespace Modules
  
}//end namespace SBL



#endif
