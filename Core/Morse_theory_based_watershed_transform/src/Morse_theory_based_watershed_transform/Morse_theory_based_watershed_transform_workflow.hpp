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

#include <SBL/Modules/Module_based_workflow.hpp>

#include <SBL/Modules/Morse_theory_based_watershed_transform_module.hpp>

#include <SBL/Modules/Nearest_neighbors_graph_builder_module.hpp>

#include <SBL/Models/Points_d_file_loader.hpp>

#include "Weights_file_loader.hpp"



template <class Traits, bool MaximumTag = false>
class T_Morse_theory_based_watershed_transform_workflow
{

public:

  typedef SBL::Models::T_Points_d_file_loader<typename Traits::Point_d>           Points_loader;

  typedef SBL::Models::T_Weights_file_loader<typename Traits::FT>                 Weights_loader;

  typedef SBL::Modules::T_Nearest_neighbors_graph_builder_module<Traits>          NNG_module;

  typedef SBL::Modules::T_Module_conjunction<Points_loader, Weights_loader>       Points_and_weights_module;

  typedef SBL::Modules::T_Morse_theory_based_watershed_transform_module<Traits, 
									MaximumTag> Watershed_transform_module;

private:

  typedef typename SBL::Modules::Module_based_workflow::Vertex                    Workflow_vertex;

private:

  SBL::Modules::Module_based_workflow         m_workflow;

public:

  static inline void set_points_for_graph(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    Points_and_weights_module& and_module = (Points_and_weights_module&)module_in;
    NNG_module& nng_module = (NNG_module&)module_out;

    if(and_module.get_conjunction_1()->get_number_of_data() == 0)
      return;

    nng_module.get_points() = new typename NNG_module::Points_vector();
    for(unsigned i = 0; i != and_module.get_conjunction_1()->get_data().size(); i++)
      nng_module.get_points()->push_back(std::make_pair(and_module.get_conjunction_1()->get_data()[i], and_module.get_conjunction_2()->get_data()[i]));
  }

  static inline void set_NNG(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    NNG_module& nng_module = (NNG_module&)module_in;
    Watershed_transform_module& watershed_module = (Watershed_transform_module&)module_out;

    for(typename boost::graph_traits<typename Traits::Nearest_neighbors_graph>::vertex_iterator 
	  it = boost::vertices(nng_module.get_nearest_neighbors_graph()).first;
	it != boost::vertices(nng_module.get_nearest_neighbors_graph()).second; it++)
      watershed_module.get_vertices().push_back(*it);

    watershed_module.get_adjacent_vertices_functor() = new typename Traits::Get_adjacent_vertices();
    watershed_module.get_adjacent_vertices_functor()->graph = &nng_module.get_nearest_neighbors_graph();

    watershed_module.get_height_function_functor() = new typename Traits::Height_function();
    watershed_module.get_height_function_functor()->graph = &nng_module.get_nearest_neighbors_graph();
  }

  inline T_Morse_theory_based_watershed_transform_workflow(const std::string& application_name, const std::string& specific_help) 
    : m_workflow(application_name)
  {
    this->m_workflow.add_helper(application_name + " is an application to make clusters of points from a computed NNG.\n" + specific_help);

    Workflow_vertex points_loader = this->m_workflow.template register_loader<Points_loader>("Points Loader");

    Workflow_vertex weights_loader = this->m_workflow.template register_loader<Weights_loader>("Weights Loader");

    Workflow_vertex points_and_weights = this->m_workflow.template make_conjunction<Points_loader, Weights_loader>(points_loader, weights_loader);

    Workflow_vertex nng = this->m_workflow.template register_module<NNG_module>("Nearest Neighbors Graph");
    this->m_workflow.make_module_flow(points_and_weights, nng, &set_points_for_graph, "points with weights");

    Workflow_vertex watershed = this->m_workflow.template register_module<Watershed_transform_module>("Watershed Transform");
    this->m_workflow.make_module_flow(nng, watershed, &set_NNG, "elevated NNG");

    this->m_workflow.set_end_module(nng);
    this->m_workflow.set_end_module(watershed);
  }

  inline void start(int argc, char *argv[])
  {
    this->m_workflow.parse_command_line(argc, argv);  
    this->m_workflow.start();  
  }
};//end Workflow
