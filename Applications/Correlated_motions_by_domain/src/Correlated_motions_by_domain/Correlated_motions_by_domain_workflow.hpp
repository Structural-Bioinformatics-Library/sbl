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
#ifndef _CORRELATED_MOTIONS_BY_DOMAIN_WORKFLOW_HPP_
#define _CORRELATED_MOTIONS_BY_DOMAIN_WORKFLOW_HPP_

/**
   \file Correlated_motions_by_domain_workflow.hpp

   \brief Generic workflow of \sbl_ref_package{Correlated_motions_by_domain} for reading the command line options of the applications and running the calculations.

   \author Frederic Cazals and Tom Dreyfus

 */

#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif

#ifndef _SBL_MODULES_MODULES_COLLECTION_HPP_
#include <SBL/Modules/Modules_collection.hpp>
#endif

//Modules

#ifndef _CORRELATED_DOMAIN_MOTIONS_MODULE_HPP_
#include "Correlated_motions_by_domain_module.hpp"
#endif

//List of classes
template <class Traits>
class T_Correlated_motions_by_domain_workflow;

  /**
     \sbl_add_package_main_class{Correlated_motions_by_domain, T_Correlated_motions_by_domain_workflow, 
     Generic workflow of \sbl_ref_package{Correlated_motions_by_domain} for reading the command line options of the applications and running the calculations.,

   \details This workflow instantiates two loaders and one module:

   \li T_Correlated_motions_by_domain_workflow::Molecular_geometry_loader : loads the input particles from a given file.
   
   \li T_Correlated_motions_by_domain_workflow::Labels_loader: sets the partners'\, mediators' and extras labels.

    \li T_Correlated_motions_by_domain_workflow::Comodo_module: computes the correlation between target domains of the input proteins.

    \tparam Traits Traits class defining the types used in the applications of \sbl_ref_package{Correlated_motions_by_domain} (see T_Correlated_motions_by_domain_traits).  
     } 
  */
template <class Traits>
class T_Correlated_motions_by_domain_workflow
{

  //Types

public:

  //! \copydoc T_Correlated_motions_by_domain_traits::Particle_annotator  
  typedef typename Traits::Particle_annotator                              Particle_annotator;

  //! \copydoc T_Correlated_motions_by_domain_traits::Molecular_geometry_loader  
  typedef typename Traits::Molecular_geometry_loader                       Molecular_geometry_loader;

  //! \copydoc T_Correlated_motions_by_domain_traits::Labels_loader  
  typedef typename Traits::Labels_loader                                   Labels_loader;

  //! \copydoc T_Correlated_motions_by_domain_module 
  typedef T_Correlated_motions_by_domain_module<Traits>                       Comodo_module;

private:

  //! \copydoc SBL::Modules::Module_based_workflow::Vertex
  typedef typename SBL::Modules::Module_based_workflow::Vertex             Workflow_vertex;

  //! \copydoc T_Correlated_motions_by_domain_traits::Particles_builder
  typedef typename Traits::Particles_builder                               Particles_builder;

  //! \copydoc T_Correlated_motions_by_domain_traits::Partner_label_traitse
  typedef typename Traits::Partner_label_traits                            Partner_label_traits;

  //! \name Attributes
  //! @{

private:

  //! Instance of the workflow representing this generic application.
  SBL::Modules::Module_based_workflow         m_workflow;

  Particle_annotator*                         m_annotator;

  Molecular_geometry_loader*                  m_molecule_loader;

  Labels_loader*                              m_labels_loader;

  Workflow_vertex                             m_comodo_vertex;

  //! \cond INTERNAL_PUBLIC_METHODS

  //! @}
  // \name Constructor
  //! @{

public:

  //! Initializes the workflow by setting the application name, the help, and building the workflow graph.
  inline T_Correlated_motions_by_domain_workflow(const std::string& application_name, const std::string& specific_help);

  //! \endcond

  //! @}
  //! \name Workflow
  //! @{

public:

  //! Starts the workflow by reading the command line options, and pushing on the stack the start vertex.
  inline void start(int argc, char *argv[]);

private :

  //! Initializes the modules of the workflow with the loaded data
  inline void initialize(void);

  //! Initializes the workflow by adding loaders, modules, and flows.
  inline void build(void);

  //! @}

};//end class T_Correlated_motions_by_domain_workflow

//Implementation

//! \cond INTERNAL_PUBLIC_METHODS
template <class Traits>
T_Correlated_motions_by_domain_workflow<Traits>::
T_Correlated_motions_by_domain_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name)
{
    this->m_workflow.add_helper(application_name + " is an application to analyze the correlation between identical domains of two conformations of the same protein, or homologous domains of two different proteins.\n" + specific_help);

  this->build(); 
}
//! \endcond

template <class Traits>
void
T_Correlated_motions_by_domain_workflow<Traits>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv);
  this->m_workflow.load(); 
  this->initialize();
  this->m_workflow.start();   
}

template <class Traits>
void
T_Correlated_motions_by_domain_workflow<Traits>::
initialize(void)
{
  Comodo_module&  comodo_module  = (Comodo_module&)this->m_workflow.get_module(this->m_comodo_vertex);

  comodo_module.get_first_particles() = new typename Comodo_module::Particles_container();
  comodo_module.get_second_particles() = new typename Comodo_module::Particles_container();

  assert(this->m_molecule_loader-> get_number_of_loaded_geometric_models() == 2);
  if (this->m_molecule_loader-> get_number_of_loaded_geometric_models() != 2) {
    std::cerr << this->m_molecule_loader-> get_number_of_loaded_geometric_models()
	      << " PDB files have been loaded while exactly 2 are expected !"
	      << std::endl;
    exit(EXIT_FAILURE);
  }
  
  if (Traits::Label_traits::get_number_of_sets_of_labels() == 0) {
    std::cerr << "At least 1 spec for domain labels has to be specifid, none has been specified !"
	      << std::endl;
    exit(EXIT_FAILURE);
  }
  
  if (Traits::Label_traits::get_number_of_sets_of_labels() > 2) {
    std::cerr << "At most 2 specs for domain labels have to be specifid, "
	      << Traits::Label_traits::get_number_of_sets_of_labels()
	      << " have been specified !"
	      << std::endl;
    exit(EXIT_FAILURE);
  }
  Particles_builder()(this->m_molecule_loader->get_geometric_model(0),
		      std::back_inserter(*comodo_module.get_first_particles()));  
  Particles_builder()(this->m_molecule_loader->get_geometric_model(1),
		      std::back_inserter(*comodo_module.get_second_particles()));

  for(unsigned i = 0; i < comodo_module.get_first_particles()->size(); i++)
    (*this->m_annotator)((*comodo_module.get_first_particles())[i]);
  
  if (Traits::Label_traits::get_number_of_sets_of_labels() == 2) {
    Traits::Label_traits::set_current_set_of_labels_index(1);
  }
  
  for(unsigned i = 0; i < comodo_module.get_second_particles()->size(); i++)
    (*this->m_annotator)((*comodo_module.get_second_particles())[i]);

  comodo_module.get_label_identifier().set_label_classifier(this->m_labels_loader->get_partner_classifier());
}

template <class Traits>
void
T_Correlated_motions_by_domain_workflow<Traits>::
build(void)
{
  this->m_annotator = this->m_workflow.template add_loader<Particle_annotator>("Particle Annotator");
  this->m_molecule_loader = this->m_workflow.template add_loader<Molecular_geometry_loader>("Molecular Geometry Loader");
  this->m_labels_loader = this->m_workflow.template add_loader<Labels_loader>("Labels Loader");

  this->m_comodo_vertex = this->m_workflow.template register_module<Comodo_module>("Comodo");
  this->m_workflow.set_start_module(this->m_comodo_vertex);
  
  this->m_workflow.set_end_module(this->m_comodo_vertex);
}

#endif
