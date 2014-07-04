#ifndef _SBL_MODULES_ENERGY_LANDSCAPE_TRANSITION_GRAPH_TOPOLOGY_MODULE_HPP_
#define _SBL_MODULES_ENERGY_LANDSCAPE_TRANSITION_GRAPH_TOPOLOGY_MODULE_HPP_

#include <SBL/Modules/Module_base.hpp>

#include <SBL/GT/Betti_numbers_1.hpp>

#include <boost/graph/connected_components.hpp>

namespace SBL
{
  namespace Modules
  {

    //List of classes
    template<class ModuleInput, class ModuleTraits>
    class T_Energy_landscape_transition_graph_topology_module;

    template<class ModuleInput, class ModuleTraits>
    class T_Energy_landscape_transition_graph_topology_module: public SBL::Modules::Module_base
    {

    public:

      typedef SBL::Modules::Module_base                                                Base;

      typedef typename ModuleTraits::Transition_graph_traits                           Transition_graph_traits;
  
    private:

      typedef typename Transition_graph_traits::Graph                                  Transition_graph;

      typedef SBL::GT::T_Betti_numbers_1<Transition_graph>                             Get_Betti_numbers_1;

      typedef typename Get_Betti_numbers_1::result_type                                Betti_numbers_1;

      //Attributes

    private:
  
      Betti_numbers_1              m_betti_numbers_total;

      std::vector<unsigned>        m_nb_cycles_per_ccs;

      bool                         m_do_betti;

    public:

      // Third, re-implement the required functions, which are virtual in the base class

      //Construction by initializing the Base class: there is no argument given to
      //the constructor of the base class, meaning that there is no command line option associated to this module
      inline T_Energy_landscape_transition_graph_topology_module(void);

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
	m_do_betti(false)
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

      if(!this->m_do_betti)
	return;

      Transition_graph& G = ((ModuleInput&)input).get_transition_graph();
      this->m_betti_numbers_total = Get_Betti_numbers_1()(G);

      if(this->m_betti_numbers_total.get<0>() == 1)
	return;

      std::vector<int> components(boost::num_vertices(G));
      boost::connected_components(G, &components[0]);

      std::vector<Transition_graph> subgraphs(this->m_betti_numbers_total.get<0>());
      
      std::vector<int> map_vertex_to_subgraph(boost::num_vertices(G), -1);
      for(unsigned i = 0; i < components.size(); i++)
	map_vertex_to_subgraph[i] = boost::add_vertex(subgraphs[components[i] ]);

      for(typename boost::graph_traits<Transition_graph>::edge_iterator it = boost::edges(G).first; it != boost::edges(G).second; it++)
	{
	  assert(map_vertex_to_subgraph[boost::source(*it, G)] >= 0);
	  assert(map_vertex_to_subgraph[boost::target(*it, G)] >= 0);
	  assert(components[boost::source(*it, G)] == components[boost::target(*it, G)]);
	  boost::add_edge(map_vertex_to_subgraph[boost::source(*it, G)],
			  map_vertex_to_subgraph[boost::target(*it, G)],
			  subgraphs[components[boost::source(*it, G)] ]);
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
    }

    
  }//end namespace Modules
  
}//end namespace SBL



#endif
