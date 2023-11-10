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

#ifndef _ITERATIVE_ALIGNMENT_WORKFLOW_HPP_
#define _ITERATIVE_ALIGNMENT_WORKFLOW_HPP_

#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif

#ifndef _SBL_MODULES_ALIGNMENT_STRUCTURES_MODULE_HPP_
#include <SBL/Modules/Alignment_structures_module.hpp>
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

namespace SBL
{
  namespace CSB
  {

//List of classes
template <class Traits>
class T_Iterative_alignment_workflow;

template <class Traits>
class T_Iterative_alignment_workflow
{

  //Types

private:

  //! \copydoc SBL::Modules::Module_based_workflow::Vertex
  typedef typename SBL::Modules::Module_based_workflow::Vertex                  Workflow_vertex;
  typedef typename Traits::Protein_loader                                       File_loader;
  typedef typename Traits::Protein_representation                               Protein;
  typedef typename Traits::Structure_builder                                    Structure_builder;
  typedef typename Traits::Structure                                            Structure;
  typedef typename Traits::Alignment_engine                                     Alignment_engine;

  //Modules
  private:
  typedef SBL::Modules::T_Alignment_structures_module<Traits, Alignment_engine> Alignment_module;

  //! \name Attributes
  //! @{

private:

  //! Instance of the workflow representing this generic application.
  SBL::Modules::Module_based_workflow         m_workflow;
  Workflow_vertex                             m_alignment_module;
  static File_loader*                         s_file_loader;
  Structure                                   m_structure_one;
  Structure                                   m_structure_two;

  //! @}
  // \name Constructor
  //! @{

public:

  //! Initializes the workflow by setting the application name, the help, and building the workflow graph.
  inline T_Iterative_alignment_workflow(const std::string& application_name, const std::string& specific_help);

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

private:

  inline void load_protein(Structure& structure, const Protein& protein);

  //
  //! @}
  //

};//end class T_Iterative_alignment_workflow

//Implementation

template <class Traits>
typename T_Iterative_alignment_workflow<Traits>::File_loader*
T_Iterative_alignment_workflow<Traits>::s_file_loader;

//Constructors

template <class Traits>
T_Iterative_alignment_workflow<Traits>::
T_Iterative_alignment_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name)
{
  this->m_workflow.add_helper("KPAX is a structural alignment algorithm introduced by Dave Ritchie (2012).\n" + specific_help);
  this->build();
}

//Methods

template <class Traits>
void
T_Iterative_alignment_workflow<Traits>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv);
  this->m_workflow.load();
  this->initialize();
  this->m_workflow.start();
}

template <class Traits>
void
T_Iterative_alignment_workflow<Traits>::
load_protein(Structure& structure, const Protein& protein)
{
  for(typename Protein::Polypeptide_chains_const_iterator it = protein.chains_begin(); it != protein.chains_end(); it++)
    {
      Structure_builder builder(it->second);
      //appends the residues to the structure after building the canonized segments and virtual atoms
      builder(structure);
    }
}

template <class Traits>
void
T_Iterative_alignment_workflow<Traits>::
initialize(void)
{
  Alignment_module& alignment = (Alignment_module&) this->m_workflow.get_module(m_alignment_module);

  //load the structures
  const Protein& one = *(this->s_file_loader->get_protein_representations()[0]);
  const Protein& two = *(this->s_file_loader->get_protein_representations()[1]);
  this->load_protein(this->m_structure_one, one);
  this->load_protein(this->m_structure_two, two);

  //add it to the alignment engine module
  alignment.get_first_structure() = &this->m_structure_one;
  alignment.get_second_structure() = &this->m_structure_two;
}

template <class Traits>
std::string
T_Iterative_alignment_workflow<Traits>::
make_prefixed_filename(const std::string& name)
{
  std::string prefix = this->m_workflow.get_output_prefix();
  std::ostringstream filename;
  filename << prefix << "_" << name;
  return filename.str();
}


template <class Traits>
void
T_Iterative_alignment_workflow<Traits>::
build(void)
{
  this->m_alignment_module = this->m_workflow.template register_module<Alignment_module>("Iterative alignment");
  this->s_file_loader = this->m_workflow.template add_loader<File_loader>("Protein representation loader");
  this->m_workflow.set_end_module(m_alignment_module);
  this->m_workflow.set_start_module(m_alignment_module);
}

  }//end namespace CSB
}//end namespace SBL

#endif
