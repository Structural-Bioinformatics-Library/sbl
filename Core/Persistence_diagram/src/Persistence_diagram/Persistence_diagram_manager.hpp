// Copyright (c) 2008-2014 Inria Sophia Antipolis - Méditerranée (France).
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
//                
//                

#include "Persistence_diagram_module.hpp"

#include <SBL/Modules/Module_manager_base.hpp>

#include "Events_file_loader.hpp"

typedef SBL::Models::T_Events_file_loader<Traits::Index_type, Traits::FT>                Events_loader;

struct Persistence_input : public SBL::Modules::Module_input
{
  Events_loader* events_loader_ptr;
  Persistence_input(Events_loader& events_loader):events_loader_ptr(&events_loader){}
  Persistence_input():events_loader_ptr(NULL) {assert(false);}
  std::vector<Traits::Weighted_vertex>::iterator new_events_begin()
  {return events_loader_ptr->get_new_events().begin();}
  std::vector<Traits::Weighted_vertex>::iterator new_events_end()
  {return events_loader_ptr->get_new_events().end();}
  std::vector<Traits::Weighted_edge>::iterator union_events_begin()
  {return events_loader_ptr->get_union_events().begin();}
  std::vector<Traits::Weighted_edge>::iterator union_events_end()
  {return events_loader_ptr->get_union_events().end();}
};

typedef SBL::Modules::T_Persistence_diagram_module<Persistence_input, Traits>  Persistence_module;

class Persistence_diagram_manager : public SBL::Modules::Module_manager_base
{

public:

  typedef SBL::Modules::Module_manager_base Base;

  // The file loader used for loading integers
  Events_loader                       events_loader;
  Persistence_module                  persistence;
  
  Persistence_diagram_manager() : Base("sbl-persistence-diagram")
  {
    //add the file loader to the manager
    Base::register_loader(events_loader);

    Base::register_module(persistence, Persistence_input(events_loader), 
			  "Building the persistence diagram incrementally...", true);

  }
};//end Manager
