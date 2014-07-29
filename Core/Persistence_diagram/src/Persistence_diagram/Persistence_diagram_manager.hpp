
#include <SBL/GT/Persistence_diagram.hpp>
#include <SBL/Modules/Persistence_diagram_module.hpp>

#include <SBL/Modules/Module_manager_base.hpp>

#include "Weighted_edges_file_loader.hpp"

typedef SBL::Models::T_Weighted_edges_file_loader<Traits::Index_type, Traits::FT>                Weighted_edges_loader;

struct Persistence_input : public SBL::Modules::Module_input
{
  Weighted_edges_loader* weighted_edges_loader_ptr;
  Persistence_input(Weighted_edges_loader& weighted_edges_loader):weighted_Edges_loader_ptr(&weighted_edges_loader){}
  Persistence_input():weighted_edges_loader_ptr(NULL) {assert(false);}
  //here conversion from points_d to elevated_points requested !
  std::vector<Traits::Weighted_Edge>::iterator weighted_edges_begin()
  {return weighted_edges_loader_ptr->get_data().begin();}
  std::vector<Traits::Weighted_edge>::iterator weighted_edges_end()
  {return weighted_edges_loader_ptr->get_data().begin();}
};

typedef SBL::Modules::T_Persistence_diagram_module<Persistence_input, Traits>  Persistence_module;

class Persistence_diagram_manager : public SBL::Modules::Module_manager_base
{

public:

  typedef SBL::Modules::Module_manager_base Base;

  // The file loader used for loading integers
  Weighted_edges_loader               weighted_edges_loader;
  Persistence_module                  persistence;
  
  Persistence_diagram_manager() : Base("sbl-persistence-diagram")
  {
    //add the file loader to the manager
    Base::register_loader(weighted_edges_loader);

    Base::register_module(persistence, Persistence_input(points_loader, weights_loader), 
			  "Building the persistence diagram incrementally...", true);

  }
};//end Manager
