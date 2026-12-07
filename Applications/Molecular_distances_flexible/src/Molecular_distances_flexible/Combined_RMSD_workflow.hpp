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

#ifndef _COMBINED_LRMSD_WORKFLOW_HPP_
#define _COMBINED_LRMSD_WORKFLOW_HPP_

#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif

#ifndef _SBL_MODULES_RMSD_COMB_EDGE_WEIGHTED_MODULE_HPP_
#include <SBL/Modules/RMSD_comb_edge_weighted_module.hpp>
#endif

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
class T_Combined_RMSD_workflow;

template <class Traits>
class T_Combined_RMSD_workflow
{

  //Types
  
private:

  //! \copydoc SBL::Modules::Module_based_workflow::Vertex
  typedef typename SBL::Modules::Module_based_workflow::Vertex                  Workflow_vertex;

  typedef typename Traits::Protein_loader                                       Protein_loader;

  typedef typename Traits::Protein_representation                               Protein_represention;

  typedef typename Traits::Structure                                            Structure;

  //Modules

  private:

  //! To compute the weighted RMSD between two structures.
  typedef SBL::Modules::T_RMSD_comb_edge_weighted_module<Traits>                Combined_RMSD_module;

  //! \name Attributes
  //! @{

private:

  //! Instance of the workflow representing this generic application.
  SBL::Modules::Module_based_workflow         m_workflow;

  Workflow_vertex                             m_combined_lrmsd_module;

  Structure*                                  m_chain_one;

  Structure*                                  m_chain_two;

  static Protein_loader*                      s_protein_loader;

  //! @}
  // \name Constructor
  //! @{

public:

  //! Initializes the workflow by setting the application name, the help, and building the workflow graph.
  inline T_Combined_RMSD_workflow(const std::string& application_name, const std::string& specific_help);

  //! @}
  //! \name Public methods
  //! @{

public:

  //! Starts the workflow by reading the command line options, and pushing the start vertex on the stack
  inline void start(int argc, char *argv[]);

  //! Initialize the workflow
  inline void initialize(void);

public:

  //! Build a custom prefix for the output names
  inline std::string make_prefixed_filename(const std::string& name);

  //! Initializes the workflow by adding loaders, modules, and flows.
  inline void build(void);

  //
  //! @}
  //

};//end class T_Combined_RMSD_workflow

//Implementation

template <class Traits>
typename T_Combined_RMSD_workflow<Traits>::Protein_loader*
T_Combined_RMSD_workflow<Traits>::s_protein_loader;

//Constructors

template <class Traits>
T_Combined_RMSD_workflow<Traits>::
T_Combined_RMSD_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name)
{
  this->m_workflow.add_helper("The local structural comparison package allows comparison between subdomains of proteins.\n" + specific_help);
  this->build();
}

//Methods

template <class Traits>
void
T_Combined_RMSD_workflow<Traits>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv);
  this->m_workflow.load();
  this->initialize();
  this->m_workflow.start();
}

template <class Traits>
void
T_Combined_RMSD_workflow<Traits>::
initialize(void)
{
  assert(this->s_protein_loader->get_protein_representations().size() == 2);
  assert(this->s_protein_loader->get_protein_representations()[0]->get_number_of_chains() == 1);
  assert(this->s_protein_loader->get_protein_representations()[1]->get_number_of_chains() == 1);

  this->m_chain_one = new Structure(this->s_protein_loader->get_protein_representations()[0]->chains_begin()->second.residues_begin(),
                                    this->s_protein_loader->get_protein_representations()[0]->chains_begin()->second.residues_end());

  this->m_chain_two = new Structure(this->s_protein_loader->get_protein_representations()[1]->chains_begin()->second.residues_begin(),
                                    this->s_protein_loader->get_protein_representations()[1]->chains_begin()->second.residues_end());

  Combined_RMSD_module& clrmsd_module = (Combined_RMSD_module&) this->m_workflow.get_module(m_combined_lrmsd_module);

  clrmsd_module.get_first_structure() = this->m_chain_one;
  clrmsd_module.get_second_structure() = this->m_chain_two;
  clrmsd_module.load_motifs_from_file();
}

template <class Traits>
std::string
T_Combined_RMSD_workflow<Traits>::
make_prefixed_filename(const std::string& name)
{
  std::string prefix = this->m_workflow.get_output_prefix();
  std::ostringstream filename;
  filename << prefix << "_" << name;
  return filename.str();
}


template <class Traits>
void
T_Combined_RMSD_workflow<Traits>::
build(void)
{
  this->m_combined_lrmsd_module = this->m_workflow.template register_module<Combined_RMSD_module>("Combined RMSD");
  this->s_protein_loader = this->m_workflow.template add_loader<Protein_loader>("Protein loader");
  this->m_workflow.set_start_module(m_combined_lrmsd_module);
  this->m_workflow.set_end_module(m_combined_lrmsd_module);
}

#endif
