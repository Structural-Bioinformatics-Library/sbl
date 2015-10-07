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

#include <SBL/Modules/Nearest_neighbors_graph_builder_module.hpp>

#include <SBL/Models/Points_d_file_loader.hpp>

#include "Weights_file_loader.hpp"



template <class Traits>
class T_Morse_theory_based_analyzer_for_NNG_workflow
{

public:

  typedef SBL::Models::T_Points_d_file_loader<typename Traits::Point_d>           Points_loader;

  typedef SBL::Models::T_Weights_file_loader<typename Traits::FT>                 Weights_loader;

  typedef SBL::Modules::T_Nearest_neighbors_graph_builder_module<Traits>          NNG_module;

  typedef SBL::Modules::T_Morse_theory_based_analyzer_for_NNG_module<Traits>      MTB_analyzer_module;

private:

  typedef typename SBL::Modules::Module_based_workflow::Vertex                    Workflow_vertex;

private:

  SBL::Modules::Module_based_workflow         m_workflow;
  Points_loader*                              m_points_loader;
  Weights_loader*                             m_weights_loader;
  NNG_module   *                              m_nng_module;

public:

  inline void set_points_for_graph(void)
  {
    if(m_points_loader->get_number_of_loaded_geometric_model_ensembles() == 0)
      return;

    m_nng_module->get_points() = new typename NNG_module::Points_vector();
    for(unsigned i = 0; i != m_points_loader->get_geometric_model_ensemble(0).size(); i++)
      m_nng_module->get_points()->push_back(std::make_pair(m_points_loader->get_geometric_model_ensemble(0)[i], m_weights_loader->get_data()[i]));
  }

  static inline void set_NNG(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    NNG_module& nng_module = (NNG_module&)module_in;
    MTB_analyzer_module& MSW_module = (MTB_analyzer_module&)module_out;

    MSW_module.get_nearest_neighbors_graph() = &nng_module.get_nearest_neighbors_graph();
    MSW_module.get_Morse_function() = new typename Traits::Morse_function();
    MSW_module.get_Morse_function()->graph = MSW_module.get_nearest_neighbors_graph();
  }

  inline T_Morse_theory_based_analyzer_for_NNG_workflow(const std::string& application_name, const std::string& specific_help) 
    : m_workflow(application_name)
  {
    this->m_workflow.add_helper(application_name + " is an application to make clusters of points from a computed NNG.\n" + specific_help);

    m_points_loader = this->m_workflow.template register_loader<Points_loader>("D-points Loader");
    m_weights_loader = this->m_workflow.template register_loader<Weights_loader>("Heights Loader");

    Workflow_vertex nng = this->m_workflow.template register_module<NNG_module>("Nearest Neighbors Graph");
    m_nng_module = (NNG_module*)&this->m_workflow.get_module(nng);
    this->m_workflow.set_start_module(nng);

    Workflow_vertex MSW = this->m_workflow.template register_module<MTB_analyzer_module>("Morse Theory Based Analysis");
    this->m_workflow.make_module_flow(nng, MSW, &set_NNG, "elevated NNG");

    this->m_workflow.set_end_module(nng);
    this->m_workflow.set_end_module(MSW);
  }

  inline void start(int argc, char *argv[])
  {
    this->m_workflow.parse_command_line(argc, argv);   
    this->m_workflow.load();  
    this->set_points_for_graph();   
    this->m_workflow.start();  
  }
};//end Workflow
