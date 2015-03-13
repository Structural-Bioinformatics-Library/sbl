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
#ifndef _SPACE_FILLING_MODEL_INTERFACE_WORKFLOW_HPP_
#define _SPACE_FILLING_MODEL_INTERFACE_WORKFLOW_HPP_

/**
   \file Space_filling_model_interface_workflow.hpp

   \brief Generic workflow of \sbl_ref_package{Space_filling_model_interface} for reading the command line options of the applications and running the calculations.
   \author Frederic Cazals and Tom Dreyfus

*/

#define VERSION "0.1047-3.6-Ic-107"

#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif

//Modules

#ifndef _SBL_MODULES_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MODULE_HPP_
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#endif

#ifndef _SBL_MODULES_MOLECULAR_STRUCTURE_CLASSIFIER_MODULE_HPP_
#include <SBL/Modules/Molecular_structure_classifier_module.hpp>
#endif

#ifndef _SBL_MODULES_BURIED_SURFACE_AREA_WITH_LABELS_MODULE_HPP_
#include <SBL/Modules/Buried_surface_area_with_labels_module.hpp>
#endif

#ifndef _SBL_MODULES_MOLECULAR_INTERFACES_MODULE_HPP_
#include <SBL/Modules/Molecular_interfaces_module.hpp>
#endif

//List of classes
template <class Traits> 
class T_Space_filling_model_interface_workflow;


/**
   \sbl_add_package_main_class{Space_filling_model_interface, T_Space_filling_model_interface_workflow, 
    Generic workflow of \sbl_ref_package{Space_filling_model_interface} for reading the command line options of the applications and running the calculations.,  

    \details This workflow instantiates two loaders and four modules:

    \li T_Space_filling_model_interface_workflow::File_loader : loads the input particles from a given file.

    \li T_Space_filling_model_interface_workflow::Labels_loader: sets the partners'\, mediators' and extras labels.

    \li T_Space_filling_model_interface_workflow::Alpha_complex_module: builds the \sbl_eql{\alpha}-complex of the input particles.

    \li T_Space_filling_model_interface_workflow::Structure_classifier_module: classifies the particles following their system's labels.

    \li T_Space_filling_model_interface_workflow::BSA_module (optional): computes the Buried Surface Area of each input partner.

    \li T_Space_filling_model_interface_workflow::Interfaces_module: builds the binary interfaces between  each pair of partners having an interface.

    \tparam Traits Traits class defining the types used in the applications of \sbl_ref_package{Space_filling_model_interface} (see T_Space_filling_model_interface_traits).  

   }
*/
template <class Traits>
class T_Space_filling_model_interface_workflow
{

  //Types

public:

  //! \copydoc T_Space_filling_model_interface_traits::Annotations_loader  
  typedef typename Traits::Annotations_loader                                 Annotations_loader;

  //! \copydoc T_Space_filling_model_interface_traits::File_loader  
  typedef typename Traits::File_loader                                        File_loader;

  //! \copydoc SBL::Modules::T_Module_conjunction
  typedef SBL::Modules::T_Module_conjunction<Annotations_loader, File_loader> Annotations_and_molecule_module;

  //! \copydoc T_Space_filling_model_interface_traits::Labels_loader  
  typedef typename Traits::Labels_loader                                      Labels_loader;

  //! \copydoc SBL::Modules::T_Alpha_complex_of_molecular_model_module
  typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>     Alpha_complex_module;

  //! \copydoc SBL::Modules::T_Module_conjunction
  typedef SBL::Modules::T_Module_conjunction<Labels_loader,
					     Alpha_complex_module>            Labels_and_alpha_complex_module;

  //! \copydoc SBL::Modules::T_Molecular_structure_classifier_module
  typedef SBL::Modules::T_Molecular_structure_classifier_module<Traits>       Structure_classifier_module;

  //! \copydoc SBL::Modules::T_Buried_surface_area_with_labels_module
  typedef SBL::Modules::T_Buried_surface_area_with_labels_module<Traits>      BSA_module;

  //! \copydoc SBL::Modules::T_Molecular_interfaces_module
  typedef SBL::Modules::T_Molecular_interfaces_module<Traits>                 Interfaces_module;

private:

  //! \copydoc SBL::Modules::Module_based_workflow::Vertex
  typedef typename SBL::Modules::Module_based_workflow::Vertex                Workflow_vertex;

  //! \copydoc T_Space_filling_model_interface_traits::Particles_builder
  typedef typename Traits::Particles_builder                                  Particles_builder;

  //! \name Attributes
  //! @{

private:

  //! Instance of the workflow representing this generic application.
  SBL::Modules::Module_based_workflow         m_workflow;

  //! \cond INTERNAL_PUBLIC_METHODS

  //! @}
  // \name Constructor
  //! @{

public:

  //! Initializes the workflow by setting the application name, the help, and building the workflow graph.
  inline T_Space_filling_model_interface_workflow(const std::string& application_name, const std::string& specific_help);

  //! \endcond

  //! @}
  //! \name Workflow
  //! @{

public:

  //! Starts the workflow by reading the command line options, and pushing on the stack the start vertex.
  inline void start(int argc, char *argv[]);

private :

  //! Sets the loaded annotations of the input particles of the alpha-complex.
  static inline void set_annotated_molecule_for_acomplex(SBL::Modules::Module_base& module_in, 
							 SBL::Modules::Module_base& module_out);

  //! Sets the labels classifier and the \sbl_eql{\alpha}-complex for the structure classifier.
  static inline void set_labels_and_geometric_model_for_structure_classifier(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  //! Sets the alpha-complex with labels over the particles for BSA calculations.
  static inline void set_molecular_structure_for_bsa(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  //! Sets the structure classifier for the interfaces builder.
  static inline void set_classifier_for_interfaces(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  //! Initializes the workflow by adding loaders, modules, and flows.
  inline void initialize(void);

  //! @}

};//end class T_Space_filling_model_interface_workflow

//Implementation

//! \cond INTERNAL_PUBLIC_METHODS

template <class Traits>
T_Space_filling_model_interface_workflow<Traits>::
T_Space_filling_model_interface_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name)
{
  this->m_workflow.add_helper(application_name + " is an application to model interfaces within a macro-molecular assembly,\nat atomic or coarse grain resolution. The interface particles are reported,\ntogether with a number of geometric, topological and bio-physical statistics describing the interfaces.\n" + specific_help);
  
  this->initialize();    
}

//! \endcond

template <class Traits>
void
T_Space_filling_model_interface_workflow<Traits>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv);  
  this->m_workflow.start();  
}

template <class Traits>
void
T_Space_filling_model_interface_workflow<Traits>::
set_annotated_molecule_for_acomplex(SBL::Modules::Module_base& module_in, 
				    SBL::Modules::Module_base& module_out)
{
  Annotations_and_molecule_module& and_module = (Annotations_and_molecule_module&)module_in;
  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)module_out;

  Particles_builder()(and_module.get_conjunction_2()->get_data().get_model(and_module.get_conjunction_2()->get_model_number()),
		      std::back_inserter(alpha_complex_module.get_particles()));
  alpha_complex_module.get_triangulation().set_added_radius(and_module.get_conjunction_2()->get_radius_of_water_probe());

  for(unsigned i = 0; i < alpha_complex_module.get_particles().size(); i++)
    (*and_module.get_conjunction_1())(alpha_complex_module.get_particles()[i]);
}

template <class Traits>
void
T_Space_filling_model_interface_workflow<Traits>::
set_labels_and_geometric_model_for_structure_classifier(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Labels_and_alpha_complex_module& and_module = (Labels_and_alpha_complex_module&)module_in;
  Structure_classifier_module& classifier_module = (Structure_classifier_module&)module_out;

  classifier_module.get_partner_classifier() = &and_module.get_conjunction_1()->get_partner_classifier();
  classifier_module.get_mediator_classifier() = &and_module.get_conjunction_1()->get_mediator_classifier();
  classifier_module.get_extra_classifier() = &and_module.get_conjunction_1()->get_extra_classifier();
  classifier_module.get_molecular_model() = &and_module.get_conjunction_2()->get_alpha_complex();
}

template <class Traits>
void
T_Space_filling_model_interface_workflow<Traits>::
set_molecular_structure_for_bsa(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Structure_classifier_module& classifier_module = (Structure_classifier_module&)module_in;
  BSA_module& bsa_module = (BSA_module&)module_out;

  bsa_module.get_alpha_complex() = &classifier_module.get_classifier().get_model_classifier().get_geometric_model();
}

template <class Traits>
void
T_Space_filling_model_interface_workflow<Traits>::
set_classifier_for_interfaces(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Structure_classifier_module& classifier_module = (Structure_classifier_module&)module_in;
  Interfaces_module& interfaces_module = (Interfaces_module&)module_out;

  interfaces_module.get_structure_classifier() = &classifier_module.get_classifier();
}


template <class Traits>
void
T_Space_filling_model_interface_workflow<Traits>::
initialize(void)
{
  Workflow_vertex annotations_loader = this->m_workflow.template register_loader<Annotations_loader>("Annotations Loader");
  Workflow_vertex mol_loader = this->m_workflow.template register_loader<File_loader>("Molecule File Loader");

  Workflow_vertex annotations_and_mol = this->m_workflow.template make_conjunction<Annotations_loader, File_loader>(annotations_loader, mol_loader);

  Workflow_vertex labels_loader = this->m_workflow.template register_loader<Labels_loader>("Labels Loader");

  Workflow_vertex acomplex = this->m_workflow.template register_module<Alpha_complex_module>("Alpha Complex");
  this->m_workflow.make_module_flow(annotations_and_mol, acomplex, &set_annotated_molecule_for_acomplex, "annotated molecule");

  Workflow_vertex labels_and_alpha_complex = this->m_workflow.template make_conjunction<Labels_loader, Alpha_complex_module>(labels_loader, acomplex);

  Workflow_vertex sclassifier = this->m_workflow.template register_module<Structure_classifier_module>("Structure Classifier");
  this->m_workflow.make_module_flow(labels_and_alpha_complex, sclassifier, &set_labels_and_geometric_model_for_structure_classifier, "labels and molecular model");
  this->m_workflow.set_end_module(sclassifier);

  this->m_workflow.set_end_module(sclassifier);

  Workflow_vertex bsa = this->m_workflow.template register_module<BSA_module>("Buried Surface Area");
  this->m_workflow.make_optional_module(bsa, "bsa", "Run BSA calculations");
  this->m_workflow.make_module_flow(sclassifier, bsa, &set_molecular_structure_for_bsa, "molecular structure");

  this->m_workflow.set_end_module(bsa);

  Workflow_vertex interfaces = this->m_workflow.template register_module<Interfaces_module>("Molecular Interfaces Builder");
  this->m_workflow.make_module_flow(sclassifier, interfaces, &set_classifier_for_interfaces, "classifier");

  this->m_workflow.set_end_module(interfaces);
}

#endif
