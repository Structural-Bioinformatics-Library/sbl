#ifndef _SBL_MODULES_TRANSITION_GRAPH_BUILDERFROM_DB_OF_CRITICAL_POINTS_MODULE_HPP_
#define _SBL_MODULES_TRANSITION_GRAPH_BUILDERFROM_DB_OF_CRITICAL_POINTS_MODULE_HPP_


#include <SBL/Modules/Module_base.hpp>
#include <SBL/Models/Sample_manipulators.hpp>

namespace SBL
{
  namespace Modules
  {

    //List of classes
    template<class ModuleInput, class ModuleTraits>
    class T_Transition_graph_builder_from_DB_of_critical_points_module;

    template<class ModuleInput, class ModuleTraits>
    class T_Transition_graph_builder_from_DB_of_critical_points_module: public SBL::Modules::Module_base
    {

    public:

      typedef SBL::Modules::Module_base                        Base;

      typedef typename ModuleTraits::Transition_graph_traits   Transition_graph_traits;

      typedef typename Transition_graph_traits::Graph          Transition_graph;

      typedef typename ModuleTraits::EL_sample_rep             EL_sample_rep;
      
      //Attributes

    private:
  
      bool                       m_discard_loops;

      unsigned                   m_num_vertices;

      unsigned                   m_num_edges;

      Transition_graph           m_graph;
  
    public:

      inline T_Transition_graph_builder_from_DB_of_critical_points_module(void);

      inline std::string get_output_prefix(void)const;

      inline void run(SBL::Modules::Module_input& input, bool verbose, std::ostream& out);

      inline void statistics(std::ostream& out);

      inline void report(const std::string& prefix);

    private:

      template <class InputIterator>
      inline unsigned get_number_of_vertices(InputIterator begin, InputIterator end)const;

      template <class InputIterator>
      inline void build_minima(unsigned n, InputIterator begin, InputIterator end);

      template <class EdgesContainer, class InputIterator>
      inline void build_transitions(const EdgesContainer& edges, InputIterator begin, InputIterator end);

    };//end T_Transition_graph_builder_from_DB_of_critical_points_module

    //Implementation

    template<class ModuleInput, class ModuleTraits>
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleInput, ModuleTraits>::
    T_Transition_graph_builder_from_DB_of_critical_points_module(void)  
      : Base("Transition Graph Builder from DB of Critical Points"),
	m_discard_loops(false),
	m_num_vertices(0),
	m_num_edges(0)
    {
      Base::get_options()->add_options()
	("discard-loops", boost::program_options::value<bool>(&this->m_discard_loops)->default_value(false)->implicit_value(true), "Discard all the transition states incident to only one minimum.");
    }
    
    template<class ModuleInput, class ModuleTraits>
    std::string
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleInput, ModuleTraits>::
    get_output_prefix(void)const
    {
      if(this->m_discard_loops)
	return "_dicard_loops_";
      else
	return "";
    }    
  
    template<class ModuleInput, class ModuleTraits>
    void
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleInput, ModuleTraits>::
    run(SBL::Modules::Module_input& input, bool verbose, std::ostream& out)
    {
      ModuleInput& input_spe = (ModuleInput&)input;
      this->m_graph.clear();

      this->m_num_vertices = this->get_number_of_vertices(input_spe.edges().begin(), input_spe.edges().end());
      this->m_num_edges = input_spe.edges().size();
      if(verbose)
	out << "Building vertices of the transition graph..." << std::endl;
      this->build_minima(this->m_num_vertices, input_spe.minima_begin(), input_spe.minima_end());
      if(verbose)
	out << "Building edges of the transition graph..." << std::endl;
      this->build_transitions(input_spe.edges(), input_spe.transitions_begin(), input_spe.transitions_end());
    }
  
    template<class ModuleInput, class ModuleTraits>
    void
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleInput, ModuleTraits>::
    statistics(std::ostream& out)
    {
      out << " Transition Graph Builder statistics..." << std::endl;
      out << Transition_graph_traits::num_minima(this->m_graph) << " minima in graph." << std::endl;
      out << Transition_graph_traits::num_transition_states(this->m_graph) << " transition states in graph." << std::endl;
      out <<  (this->m_num_edges - Transition_graph_traits::num_transition_states(this->m_graph)) << " discarded transition(s)." << std::endl;
    }
  
    template<class ModuleInput, class ModuleTraits>
    void
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleInput, ModuleTraits>::
    report(const std::string& prefix)
    {
      std::ofstream out((prefix + "_tg.xml").c_str());
      boost::archive::xml_oarchive* archive = new boost::archive::xml_oarchive(out);
      *archive << boost::serialization::make_nvp("transition_graph", this->m_graph);
      delete archive;
      out.close();
    }

    template<class ModuleInput, class ModuleTraits>
    template <class InputIterator>
    unsigned
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleInput, ModuleTraits>::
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

    template<class ModuleInput, class ModuleTraits>
    template <class InputIterator>
    void
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleInput, ModuleTraits>::
    build_minima(unsigned n, InputIterator begin, InputIterator end)
    {
      for(unsigned i = 0; i < n; i++)
	{
	  typename Transition_graph_traits::Minimum m;
	  if(begin == end)
	    {
	      m = Transition_graph_traits::add_minimum(this->m_graph);
	      SBL::Models::default_sample(this->m_graph[m]); 
	    }
	  else
	    {
	      EL_sample_rep sample = *begin;
	      m = Transition_graph_traits::add_minimum(sample, this->m_graph);
	      begin++;
	    }
	  Transition_graph_traits::set_weight(this->m_graph, m, 1./n);
	}
    }

    template<class ModuleInput, class ModuleTraits>
    template <class EdgesContainer, class InputIterator>
    void
    T_Transition_graph_builder_from_DB_of_critical_points_module<ModuleInput, ModuleTraits>::
    build_transitions(const EdgesContainer& edges, InputIterator begin, InputIterator end)
    {
      for(unsigned i = 0; i < edges.size(); i++)
	if(!this->m_discard_loops || edges[i].first != edges[i].second)
	  {
	    if(begin == end)
	      {
		SBL::Models::default_sample(this->m_graph[Transition_graph_traits::add_transition_state(edges[i].first, edges[i].second, this->m_graph).first]);
	      }
	    else
	      {
		EL_sample_rep sample = *begin;
		if(SBL::Models::get_sample(this->m_graph[edges[i].first]).get_height() < SBL::Models::get_sample(sample).get_height() &&
		   SBL::Models::get_sample(this->m_graph[edges[i].second]).get_height() < SBL::Models::get_sample(sample).get_height())
		  Transition_graph_traits::add_transition_state(edges[i].first, edges[i].second, sample, this->m_graph);
		else
		  std::cerr << "Warning: found transition lower than incident minima !" << std::endl;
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
