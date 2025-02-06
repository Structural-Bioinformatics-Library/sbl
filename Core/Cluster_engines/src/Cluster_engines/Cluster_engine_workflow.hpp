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

#include <SBL/Modules/Cluster_engine_module.hpp>

#include <SBL/Models/Points_d_file_loader_generic.hpp>

#include <SBL/Models/Point_adaptor.hpp>

template <class Traits>
class T_Cluster_engine_workflow
{

public:

  typedef SBL::Models::T_Points_d_file_loader_generic<typename Traits::Point, SBL::Models::Point_filler<typename Traits::Point>>             Points_loader;

  typedef SBL::Modules::T_Cluster_engine_module<Traits>                           Cluster_engine_module;

private:

  typedef typename SBL::Modules::Module_based_workflow::Vertex                    Workflow_vertex;

private:

  SBL::Modules::Module_based_workflow         m_workflow;
  Points_loader*                              m_loader;
  Workflow_vertex                             m_cluster;

public:

  inline T_Cluster_engine_workflow(const std::string& application_name, const std::string& specific_help) 
    : m_workflow(application_name)
  {
    this->m_workflow.add_helper(application_name + " is an application to make clusters of points.\n" + specific_help);

    this->m_loader = this->m_workflow.template add_loader<Points_loader>("D-points Loader");
    
    this->m_cluster = this->m_workflow.template register_module<Cluster_engine_module>("Cluster Engine");
    this->m_workflow.set_start_module(this->m_cluster);
    this->m_workflow.set_end_module(this->m_cluster);
  }
  
  inline void start(int argc, char *argv[])
  {
    this->m_workflow.parse_command_line(argc, argv);   
    this->m_workflow.load();
    ((Cluster_engine_module&)this->m_workflow.get_module(this->m_cluster)).get_points() = &this->m_loader->get_data();
    this->m_workflow.start();  
  }
  
};//end Workflow
