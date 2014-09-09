
#include "Persistence_diagram_module.hpp"

#include <SBL/Modules/Module_based_workflow.hpp>

#include "Events_file_loader.hpp"

typedef SBL::Models::T_Events_file_loader<Traits::Index_type, Traits::FT>                Events_loader;
typedef SBL::Modules::T_Persistence_diagram_module<Traits>  Persistence_module;

void set_events(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
{
  
  Events_loader& events_loader = (Events_loader&)loader;
  Persistence_module& persistence_module = (Persistence_module&)module;
  std::copy(events_loader.get_new_events().begin(),
	    events_loader.get_new_events().end(), 
	    std::inserter(persistence_module.get_sorted_vertices(), 
			  persistence_module.get_sorted_vertices().begin()));
  std::copy(events_loader.get_union_events().begin(),
	    events_loader.get_union_events().end(), 
	    std::inserter(persistence_module.get_sorted_edges(), 
			  persistence_module.get_sorted_edges().begin()));
};


class Persistence_diagram_manager : public SBL::Modules::Module_based_workflow
{

public:

  typedef SBL::Modules::Module_based_workflow Base;
  
  Persistence_diagram_manager() : Base("sbl-persistence-diagram")
  {
    //add the file loader to the manager
    typename Base::Vertex loader = Base::register_loader<Events_loader>("Events Loader");

    typename Base::Vertex persistence = Base::register_module<Persistence_module>("Persistence");

    Base::make_loader_flow(loader, persistence, &set_events, "new and union events");
    
    Base::set_end_module(persistence);

  }
};//end Manager
