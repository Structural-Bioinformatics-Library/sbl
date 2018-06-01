// Copyright (c) 2008-2016 Inria Sophia Antipolis - Méditerranée (France).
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
//                 Simon Marillet <simon.marillet@inria.fr>
//                
//
#ifndef _EMD_SEQUENCES_WORKFLOW_HPP_
#define _EMD_SEQUENCES_WORKFLOW_HPP_

#include <SBL/Modules/Module_based_workflow.hpp>

#include <SBL/Modules/Earth_mover_distance_module.hpp>

template <class Traits>
class T_EMD_sequences_workflow
{

public:

  typedef SBL::Modules::T_Earth_mover_distance_module<Traits>      EMD_module;

private:

  typedef typename Traits::Sequences_loader                        Sequences_loader;

  typedef typename SBL::Modules::Module_based_workflow::Vertex     Workflow_vertex;

private:

  SBL::Modules::Module_based_workflow         m_workflow;
  Workflow_vertex                             m_EMD;
  Sequences_loader*                           m_loader;
  EMD_module*                                 m_EMD_module;

public:

  inline void initialize_emd(void)
  {
    
    Traits::EMD_distance::initialize_distances(this->m_loader->get_clonotype_ensemble(0), this->m_loader->get_clonotype_ensemble(1), this->m_loader->get_sequence_type());
    
    this->m_EMD_module->get_source() = new std::vector<typename Traits::EMD_vertices_accessor::Weighted_vertex>();
    this->m_EMD_module->get_demand() = new std::vector<typename Traits::EMD_vertices_accessor::Weighted_vertex>();
    for(unsigned i = 0; i < this->m_loader->get_weights(0).size(); i++)
      this->m_EMD_module->get_source()->push_back(typename Traits::EMD_vertices_accessor::Weighted_vertex(i, this->m_loader->get_weights(0)[i]/this->m_loader->get_total_weight(0)));
    for(unsigned i = 0; i < this->m_loader->get_weights(1).size(); i++)
      this->m_EMD_module->get_demand()->push_back(typename Traits::EMD_vertices_accessor::Weighted_vertex(i, this->m_loader->get_weights(1)[i]/this->m_loader->get_total_weight(1)));
  }

  inline T_EMD_sequences_workflow(const std::string& application_name, const std::string& specific_help) 
    : m_workflow(application_name)
  {
    this->m_workflow.add_helper(application_name + " is an application to compare set of vertices.\n" + specific_help);

    this->m_loader = this->m_workflow.template add_loader<Sequences_loader>("Sequences Loader");

    this->m_EMD = this->m_workflow.template register_module<EMD_module>("EMD");
    this->m_EMD_module = (EMD_module*)&this->m_workflow.get_module(this->m_EMD);
    this->m_workflow.set_start_module(this->m_EMD);
    this->m_workflow.set_end_module(this->m_EMD);
  }

  inline ~T_EMD_sequences_workflow(void) 
  {
    delete  this->m_EMD_module->get_source();
    delete  this->m_EMD_module->get_demand();
  }

  inline void start(int argc, char *argv[])
  {
    this->m_workflow.parse_command_line(argc, argv); 
    this->m_workflow.load();  
    this->initialize_emd(); 
    this->m_workflow.start();  
    
  }
};//end class T_EMD_sequences_workflow

#endif
