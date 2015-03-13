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

#include <SBL/Modules/Morse_theory_based_analyzer_module.hpp>

#include "Graph_loader.hpp"



template <class Traits>
class T_Morse_theory_based_analyzer_for_vertex_weighted_graph_workflow
{

public:

  typedef SBL::Models::T_Graph_loader<typename Traits::Graph, typename Traits::Get_weight::FT>  Graph_loader;
  
  typedef SBL::Modules::T_Morse_theory_based_analyzer_for_vertex_weighted_graph_module<Traits>  MTB_analyzer_module;

private:

  typedef typename SBL::Modules::Module_based_workflow::Vertex                    Workflow_vertex;

private:

  SBL::Modules::Module_based_workflow         m_workflow;
  Workflow_vertex                             m_MSW;
public:

  static inline void set_graph(SBL::Modules::Loader_base& loader, SBL::Modules::Module_base& module)
  {
    Graph_loader& graph_loader = (Graph_loader&)loader;
    MTB_analyzer_module& MSW_module = (MTB_analyzer_module&)module;

    MSW_module.get_weighted_graph() = &graph_loader.get_graph();
    MSW_module.get_Morse_function() = new typename MTB_analyzer_module::Morse_function();
  }

  inline T_Morse_theory_based_analyzer_for_vertex_weighted_graph_workflow(const std::string& application_name, const std::string& specific_help) 
    : m_workflow(application_name)
  {
    this->m_workflow.add_helper(application_name + " is an application to make clusters of points from a computed weighted_graph.\n" + specific_help);

    Workflow_vertex graph_loader = this->m_workflow.template register_loader<Graph_loader>("Graph Loader");

    this->m_MSW = this->m_workflow.template register_module<MTB_analyzer_module>("Morse Theory Based Analysis");
    this->m_workflow.make_loader_flow(graph_loader, this->m_MSW, &set_graph, "weighted graph");

    this->m_workflow.set_end_module(this->m_MSW);
  }

  inline void start(int argc, char *argv[])
  {
    this->m_workflow.parse_command_line(argc, argv);  
    this->m_workflow.start();  

    // this->m_workflow.get_module(this->m_MSW).get_Morse_theory_based_analyzer().get_connected_component_before_death();
    
  }
};//end Workflow
