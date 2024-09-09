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
// Author(s)     : Frédéric Cazals
//                 Tom Dreyfus
//                 Romain Tetley
// Contact       : sbl-contact@inria.fr
//
//

#ifndef _LOCAL_STRUCTURAL_COMPARISON_WORKFLOW_HPP_
#define _LOCAL_STRUCTURAL_COMPARISON_WORKFLOW_HPP_

#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif

#include "Subdomain_comparator_module.hpp"

//Standard libraries

#ifndef _STL_MAP_
#define _STL_MAP_
#include <map>
#endif

#ifndef _STL_MATH_H_
#define _STL_MATH_H_
#include <math.h>
#endif

//List of classes
template <class Traits>
class T_Local_structural_comparison_workflow;

template <class Traits>
class T_Local_structural_comparison_workflow
{

  //Types
  
private:

  //! \copydoc SBL::Modules::Module_based_workflow::Vertex
  typedef typename SBL::Modules::Module_based_workflow::Vertex                  Workflow_vertex;

  typedef typename Traits::Labels_loader                                        Labels_loader;

  typedef typename Traits::Protein_loader                                       Protein_loader;

  typedef typename Traits::Protein_representation                               Protein_represention;

  typedef typename Traits::Structure                                            Structure;

  //Modules

  private:

  typedef SBL::Modules::T_Subdomain_comparator_module<Traits>                   Subdomain_comparator_module;

  //! \name Attributes
  //! @{

private:

  //! Instance of the workflow representing this generic application.
  SBL::Modules::Module_based_workflow         m_workflow;

  Workflow_vertex                             m_subdomain_comparator_module;

  std::vector<const Protein_represention*>    m_proteins;

  static Protein_loader*                      s_protein_loader;

  static Labels_loader*                       s_label_loader;

  //! @}
  // \name Constructor
  //! @{

public:

  //! Initializes the workflow by setting the application name, the help, and building the workflow graph.
  inline T_Local_structural_comparison_workflow(const std::string& application_name, const std::string& specific_help);

  //! @}
  //! \name Public methods
  //! @{

public:

  //! Starts the workflow by reading the command line options, and pushing the start vertex on the stack
  inline void start(int argc, char *argv[]);

  //! Initialize the workflow
  inline void initialize(void);

public:

  //! Sets a flag for the subdomain comparator to be in conformations mode
  inline void set_module_for_conformations();

  //! Build a custom prefix for the output names
  inline std::string make_prefixed_filename(const std::string& name);

  //! Initializes the workflow by adding loaders, modules, and flows.
  inline void build(void);

  //
  //! @}
  //

};//end class T_Local_structural_comparison_workflow

//Implementation

template <class Traits>
typename T_Local_structural_comparison_workflow<Traits>::Protein_loader*
T_Local_structural_comparison_workflow<Traits>::s_protein_loader;

template <class Traits>
typename T_Local_structural_comparison_workflow<Traits>::Labels_loader*
T_Local_structural_comparison_workflow<Traits>::s_label_loader;

//Constructors

template <class Traits>
T_Local_structural_comparison_workflow<Traits>::
T_Local_structural_comparison_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name)
{
  this->m_workflow.add_helper("The local structural comparison package allows comparison between subdomains of proteins.\n" + specific_help);
  this->build();
}

//Methods

template <class Traits>
void
T_Local_structural_comparison_workflow<Traits>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv);
  this->m_workflow.load();
  this->initialize();
  this->m_workflow.start();
}

template <class Traits>
void
T_Local_structural_comparison_workflow<Traits>::
initialize(void)
{
  for(std::size_t i = 0; i < s_protein_loader->get_protein_representations().size(); i++)
    this->m_proteins.push_back(s_protein_loader->get_protein_representations()[i]);
  Subdomain_comparator_module& scm_module = (Subdomain_comparator_module&) this->m_workflow.get_module(m_subdomain_comparator_module);
  scm_module.get_proteins() = this->m_proteins;
  scm_module.initialize_proteins(this->s_label_loader->get_partner_classifier());
}

template <class Traits>
void
T_Local_structural_comparison_workflow<Traits>::
set_module_for_conformations()
{
  Subdomain_comparator_module::set_conformations_flag(); 
}

template <class Traits>
std::string
T_Local_structural_comparison_workflow<Traits>::
make_prefixed_filename(const std::string& name)
{
  std::string prefix = this->m_workflow.get_output_prefix();
  std::ostringstream filename;
  filename << prefix << "_" << name;
  return filename.str();
}


template <class Traits>
void
T_Local_structural_comparison_workflow<Traits>::
build(void)
{
  this->m_subdomain_comparator_module = this->m_workflow.template register_module<Subdomain_comparator_module>("Subdomain comparator");
  this->s_protein_loader = this->m_workflow.template add_loader<Protein_loader>("Protein loader");
  this->s_label_loader = this->m_workflow.template add_loader<Labels_loader>("Sub domains loader");
  this->m_workflow.set_start_module(m_subdomain_comparator_module);
  this->m_workflow.set_end_module(m_subdomain_comparator_module);
}

#endif
