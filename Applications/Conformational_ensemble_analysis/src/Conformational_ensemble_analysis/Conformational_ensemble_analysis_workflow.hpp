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
//                 Christine Roth <christine.roth@inria.fr>
//                
//


#ifndef _CONFORMATIONAL_ENSEMBLE_ANALYSIS_WORKFLOW_HPP_
#define _CONFORMATIONAL_ENSEMBLE_ANALYSIS_WORKFLOW_HPP_

/**
\file Conformational_ensemble_analysis_workflow.hpp

   \brief  Generic workflow of \sbl_ref_package{Conformational_ensemble_analysis} for reading the command line options of the applications and running the calculations.

   \author Frederic Cazals and Tom Dreyfus and Christine Roth

 */

#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif

//Loaders

#ifndef _SBL_MODELS_CONFORMATIONS_FILE_LOADER_HPP_
#include <SBL/Models/Conformations_file_loader.hpp>
#endif

//Modules

#ifndef _CONFORMATIONAL_ENSEMBLE_SAMPLING_DIVERSITY_ANALYSIS_MODULE_HPP_
#include "Conformational_ensemble_sampling_diversity_analysis_module.hpp"
#endif

#ifndef _CONFORMATIONAL_ENSEMBLE_PAIRWISE_DISTANCES_MODULE_HPP_
#include "Conformational_ensemble_pairwise_distances_module.hpp"
#endif

#ifndef _SBL_MODULES_NEAREST_NEIGHBORS_GRAPH_BUILDER_MODULE_HPP_
#include <SBL/Modules/Nearest_neighbors_graph_builder_module.hpp>
#endif

#ifndef _CONFORMATIONAL_ENSEMBLE_MST_MODULE_HPP_
#include "Conformational_ensemble_MST_module.hpp"
#endif

#ifndef _SBL_MODULES_MORSE_THEORY_BASED_ANALYZER_MODULE_HPP_
#include <SBL/Modules/Morse_theory_based_analyzer_module.hpp>
#endif

//List of classes
template <class Traits> 
class T_Conformational_ensemble_analysis_workflow;

/**
   \sbl_add_package_main_class{Conformational_ensemble_analysis, T_Conformational_ensemble_analysis_workflow, 
    Generic workflow of \sbl_ref_package{Conformational_ensemble_analysis} for reading the command line options of the applications and running the calculations.,  

    \details This workflow instantiates one loader and five modules:

    \li T_Conformational_ensemble_analysis_workflow::Conformations_loader : loads the input conformations from a given file.

    \li T_Conformational_ensemble_analysis_workflow::Sampling_diversity_module (optional): runs analysis over the diversity of the conformation ensemble.

    \li T_Conformational_ensemble_analysis_workflow::Pairwise_distances_module (optional): computes all pairwise distances ofthe input conformaitonal ensemble.

    \li T_Conformational_ensemble_analysis_workflow::NNG_module (optional): builds the NNG of the input conformations.

    \li T_Conformational_ensemble_analysis_workflow::MST_module (optional): computes the MST of the NNG.

    \li T_Conformational_ensemble_analysis_workflow::MTB_analyzer_module (optional): runs persistence based analysis on the NNG elevated by a density function.

    \tparam Traits Traits class defining the types used in the applications of \sbl_ref_package{Conformational_ensemble_analysis} (see T_Conformational_ensemble_analysis_traits).  

   }
*/
template <class Traits> 
class T_Conformational_ensemble_analysis_workflow
{
  
public:

  //! \copydoc SBL::Models::T_Conformations_file_loader
  typedef SBL::Models::T_Conformations_file_loader<typename Traits::Conformation>            Conformations_loader;

  //! \copydoc SBL::Modules::T_Conformational_ensemble_sampling_diversity_analysis_module
  typedef SBL::Modules::T_Conformational_ensemble_sampling_diversity_analysis_module<Traits> Sampling_diversity_module;

  //! \copydoc SBL::Modules::T_Nearest_neighbors_graph_builder_module
  typedef SBL::Modules::T_Nearest_neighbors_graph_builder_module<Traits>                     NNG_module;

  //! \copydoc SBL::Modules::T_Conformational_ensemble_MST_module
  typedef SBL::Modules::T_Conformational_ensemble_MST_module<Traits>                         MST_module;


  //! \copydoc SBL::Modules::T_Conformational_ensemble_pairwise_distances_module
  typedef SBL::Modules::T_Conformational_ensemble_pairwise_distances_module<Traits>          Pairwise_distances_module;

  //! \copydoc SBL::Modules::T_Morse_theory_based_analyzer_for_NNG_module
  typedef SBL::Modules::T_Morse_theory_based_analyzer_for_NNG_module<Traits>                 MTB_analyzer_module;

private:

  //! \copydoc SBL::Modules::Module_based_workflow::Vertex
  typedef typename SBL::Modules::Module_based_workflow::Vertex                               Workflow_vertex;

  //! \name Attributes
  //! @{

private:

  SBL::Modules::Module_based_workflow         m_workflow;

  Conformations_loader*                       m_conformations_loader;
  
  Workflow_vertex                             m_nng;
  
  Workflow_vertex                             m_sampling_diversity;
  
  Workflow_vertex                             m_pairwise_distances;

  Workflow_vertex                             m_mst;


  //! \cond INTERNAL_PUBLIC_METHODS
  
  //! @}
  // \name Constructor
  //! @{

public:

  //! Initializes the workflow by setting the application name, the help, and building the workflow graph.
  inline T_Conformational_ensemble_analysis_workflow(const std::string& application_name, const std::string& specific_help);

  //! \endcond
  
  //! @}
  //! \name Workflow
  //! @{

public:

  //! Starts the workflow by reading the command line options, and pushing on the stack the start vertex.
  inline void start(int argc, char *argv[]);

private :

  //! Sets the NNG for the MST module.
  static inline void set_nng_for_mst(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  //! Sets the NNG for the MTB module.
  static inline void set_nng_for_MTB_analyzer(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  //! Initializes the modules of the workflow with the loaded data
  inline void initialize(void);

  //! Initializes the workflow by adding loaders, modules, and flows.
  inline void build(void);

  //! @}
  //! \name Serialization
  //! @{

public:

  //! After all calculations, dump a summary of all runs in a Boost XML archive.
  inline void dump_xml_summary(void);

  //! @}

};//end class T_Conformational_ensemble_analysis_workflow

//Implementation


//! \cond INTERNAL_PUBLIC_METHODS
template <class Traits>
T_Conformational_ensemble_analysis_workflow<Traits>::
T_Conformational_ensemble_analysis_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name)
{
  this->m_workflow.add_helper(application_name + " is an application to analyze a set of conformations. It allows to compute the NNG of the input set and to compute the MST of the output graph, or to make Morse based analysis on the density of the input set.\n" + specific_help);
  
  this->build();      
}

//! \endcond

template <class Traits>
void
T_Conformational_ensemble_analysis_workflow<Traits>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv); 
  this->m_workflow.load(); 
  this->initialize();
  this->m_workflow.start(); 
}

template <class Traits>
void
T_Conformational_ensemble_analysis_workflow<Traits>::
set_nng_for_mst(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  NNG_module& nng_module = (NNG_module&)module_in;
  MST_module& mst_module = (MST_module&)module_out;

  mst_module.get_nearest_neighbors_graph() = &nng_module.get_nearest_neighbors_graph();
}

template <class Traits>
void
T_Conformational_ensemble_analysis_workflow<Traits>::
set_nng_for_MTB_analyzer(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  NNG_module& nng_module = (NNG_module&)module_in;
  MTB_analyzer_module& analyzer_module = (MTB_analyzer_module&)module_out;
  
  analyzer_module.get_nearest_neighbors_graph() = &nng_module.get_nearest_neighbors_graph();
  analyzer_module.get_Morse_function() = new typename MTB_analyzer_module::Morse_function();
  analyzer_module.get_Morse_function()->graph = &nng_module.get_nearest_neighbors_graph();
}

template <class Traits>
void
T_Conformational_ensemble_analysis_workflow<Traits>::
initialize(void)
{
  NNG_module& nng_module = (NNG_module&)this->m_workflow.get_module(this->m_nng);
  Sampling_diversity_module& diversity_module = (Sampling_diversity_module&)this->m_workflow.get_module(this->m_sampling_diversity);
  Pairwise_distances_module& pairwise_distances_module = (Pairwise_distances_module&)this->m_workflow.get_module(this->m_pairwise_distances); 

  if(this->m_conformations_loader->get_number_of_loaded_geometric_model_ensembles() == 1)
    {
      nng_module.get_points() = &this->m_conformations_loader->get_geometric_model_ensemble();
      diversity_module.get_conformations() = &this->m_conformations_loader->get_geometric_model_ensemble();
      pairwise_distances_module.get_conformational_ensemble() = &this->m_conformations_loader->get_geometric_model_ensemble();
    }
}

template <class Traits>
void
T_Conformational_ensemble_analysis_workflow<Traits>::
build(void)
{
  this->m_conformations_loader = this->m_workflow.template register_loader<Conformations_loader>("Conformations Loader");

  this->m_sampling_diversity = this->m_workflow.template register_module<Sampling_diversity_module>("Sampling Diversity");
  this->m_pairwise_distances = this->m_workflow.template register_module<Pairwise_distances_module>("Pairwise_distances");
    
  this->m_nng = this->m_workflow.template register_module<NNG_module>("NNG Builder");

  this->m_workflow.set_start_module(this->m_sampling_diversity);
  this->m_workflow.set_start_module(this->m_pairwise_distances);
  this->m_workflow.set_start_module(this->m_nng);

  this->m_mst = this->m_workflow.template register_module<MST_module>("MST Analysis");
  this->m_workflow.make_module_flow(this->m_nng, this->m_mst, &set_nng_for_mst, "NNG");

  Workflow_vertex mtb = this->m_workflow.template register_module<MTB_analyzer_module>("MTB Analysis");
  this->m_workflow.make_module_flow(this->m_nng, mtb, &set_nng_for_MTB_analyzer, "NNG");

  this->m_workflow.make_optional_module(this->m_sampling_diversity, "sampling-diversity", "Run Sampling Diversity Analysis");
  this->m_workflow.make_optional_module(this->m_pairwise_distances, "pairwise-distances", "Run pairwise distances computation");
  this->m_workflow.make_optional_module(this->m_nng, "nng-builder", "Run the NNG Builder");
  this->m_workflow.make_optional_module(this->m_mst, "mst", "Run Minimal Spanning Tree Analysis");
  this->m_workflow.make_optional_module(mtb, "mtb", "Run Morse Theory Based Analysis");

  this->m_workflow.set_end_module(this->m_pairwise_distances);
  this->m_workflow.set_end_module(this->m_sampling_diversity);
  this->m_workflow.set_end_module(this->m_nng);
  this->m_workflow.set_end_module(this->m_mst);
  this->m_workflow.set_end_module(mtb);
}



template <class Traits>
void
T_Conformational_ensemble_analysis_workflow<Traits>::
dump_xml_summary(void)
{
  // m_output_prefix + 
  std::string filename =  this->m_workflow.get_output_prefix() + "_cea_statistics.xml";

  std::ofstream out(filename.c_str());

  boost::archive::xml_oarchive* ar_conf_ensemble_analysis  = new typename boost::archive::xml_oarchive(out);
  
  *ar_conf_ensemble_analysis << boost::serialization::make_nvp("sampling_diversity", 
							       (Sampling_diversity_module&)this->m_workflow.get_module(this->m_sampling_diversity));

  unsigned n = ((Sampling_diversity_module&)this->m_workflow.get_module(this->m_sampling_diversity)).get_conformations()->size();
  *ar_conf_ensemble_analysis << boost::serialization::make_nvp("nb_samples", n);
  
  *ar_conf_ensemble_analysis << boost::serialization::make_nvp("mst_of_nng", 
							       (MST_module&)this->m_workflow.get_module(this->m_mst));
  
  delete ar_conf_ensemble_analysis;
  out.close();
}

#endif
