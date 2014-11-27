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

#include <SBL/Modules/Morse_theory_based_watershed_transform_module.hpp>
#include <SBL/Modules/Nearest_neighbors_graph_builder_module.hpp>

#include <SBL/Modules/Module_manager_base.hpp>

#include <SBL/Models/Points_d_file_loader.hpp>
#include "Weights_file_loader.hpp"

typedef SBL::Models::T_Points_d_file_loader<Traits::Point_d>          Points_loader;

typedef SBL::Models::T_Weights_file_loader<Traits::FT>                Weights_loader;

struct NNG_input : public SBL::Modules::Module_input
{
  Points_loader* points_loader_ptr;
  Weights_loader* weights_loader_ptr;
  std::vector<Traits::Elevated_point> elevated_points;
  NNG_input(Points_loader& points_loader, Weights_loader& weights_loader):points_loader_ptr(&points_loader), weights_loader_ptr(&weights_loader){}
  NNG_input():points_loader_ptr(NULL), weights_loader_ptr(NULL) {assert(false);}
  //here conversion from points_d to elevated_points requested !
    std::vector<Traits::Elevated_point>::iterator points_begin()
{
  assert(points_loader_ptr->get_data().size() == weights_loader_ptr->get_data().size());
  if(elevated_points.empty())
    for(unsigned i = 0; i < points_loader_ptr->get_data().size(); i++)
      elevated_points.push_back(std::make_pair(points_loader_ptr->get_data()[i], weights_loader_ptr->get_data()[i]));
  return elevated_points.begin();
}
  std::vector<Traits::Elevated_point>::iterator points_end()  {
    assert(points_loader_ptr->get_data().size() == weights_loader_ptr->get_data().size());
    if(elevated_points.empty())
      for(unsigned i = 0; i < points_loader_ptr->get_data().size(); i++)
	elevated_points.push_back(std::make_pair(points_loader_ptr->get_data()[i], weights_loader_ptr->get_data()[i]));
    return elevated_points.end();}
};
typedef SBL::Modules::T_Nearest_neighbors_graph_builder_module<NNG_input, Traits>  NNG_module;

struct Watershed_transform_input : public SBL::Modules::Module_input
{
  NNG_module* nng_builder_module_ptr;
  Watershed_transform_input(NNG_module& nng_builder_module):nng_builder_module_ptr(&nng_builder_module){}
  const Traits::Nearest_neighbors_graph& get_graph(){return this->nng_builder_module_ptr->get_nearest_neighbors_graph();}    
};
typedef SBL::Modules::T_Morse_theory_based_watershed_transform_module<Watershed_transform_input,
								      Traits>                     Watershed_transform_module;




class Morse_theory_based_watershed_transform_manager : public SBL::Modules::Module_manager_base
{

public:

  typedef SBL::Modules::Module_manager_base Base;

  // The file loader used for loading integers
  Points_loader               points_loader;
  Weights_loader              weights_loader;
  NNG_module                  build_nng;
  Watershed_transform_module  clustering_engine;

  Morse_theory_based_watershed_transform_manager() : Base("sbl-watershed-transform")
  {
    //add the file loader to the manager
    Base::register_loader(points_loader);
    Base::register_loader(weights_loader);

    Base::register_module(build_nng, NNG_input(points_loader, weights_loader), 
			  "Building the Nearest Neighbor Graph of the Points Ensemble...", true);
    Base::register_module(clustering_engine, Watershed_transform_input(build_nng), 
			  "Clustering Analysis of the NNG using Watershed Transform...", true);

  }
};//end Manager
