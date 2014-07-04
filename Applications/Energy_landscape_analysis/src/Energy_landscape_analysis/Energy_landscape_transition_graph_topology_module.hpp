#ifndef _SBL_MODULES_ENERGY_LANDSCAPE_TRANSITION_GRAPH_TOPOLOGY_MODULE_HPP_
#define _SBL_MODULES_ENERGY_LANDSCAPE_TRANSITION_GRAPH_TOPOLOGY_MODULE_HPP_

#include <SBL/Modules/Module_base.hpp>

#include <SBL/GT/Betti_numbers_1.hpp>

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
  
      Betti_numbers_1            m_betti_numbers;

      bool                       m_do_betti;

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
      if(!this->m_do_betti)
	return;

      this->m_betti_numbers = Get_Betti_numbers_1()(((ModuleInput&)input).get_transition_graph());

    }
  
    template<class ModuleInput, class ModuleTraits>
    void
    T_Energy_landscape_transition_graph_topology_module<ModuleInput, ModuleTraits>::
    statistics(std::ostream& out)
    {
      if(!this->m_do_betti)
	return;
      
      out << "Transition Graph topology and paths statistics..." << std::endl;

      out << "Number of connected components: " << this->m_betti_numbers.get<0>();
      out << "Number of cycles: " << this->m_betti_numbers.get<1>();
    }

    
  }//end namespace Modules
  
}//end namespace SBL



#endif
