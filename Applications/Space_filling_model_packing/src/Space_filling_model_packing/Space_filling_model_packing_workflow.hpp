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
#ifndef _SPACE_FILLING_MODEL_PACKING_WORKFLOW_HPP_
#define _SPACE_FILLING_MODEL_PACKING_WORKFLOW_HPP_

/**
   \file Space_filling_model_packing_workflow.hpp

   \brief Generic workflow of \refPackage{Space_filling_model_packing} for reading the command line options of the applications and running the calculations.

   \author Frederic Cazals and Tom Dreyfus

 */

#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif

#ifndef _SBL_MODULES_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MODULE_HPP_
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#endif

#ifndef _SBL_MODULES_MOLECULAR_STRUCTURE_CLASSIFIER_MODULE_HPP_
#include <SBL/Modules/Molecular_structure_classifier_module.hpp>
#endif

#ifndef _SBL_MODULES_UNION_OF_BALLS_BOUNDARY_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_boundary_3_module.hpp>
#endif

#ifndef _SBL_MODULES_UNION_OF_BALLS_SURFACE_VOLUME_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_surface_volume_3_module.hpp>
#endif

#ifndef _SBL_MODULES_UNION_OF_BALLS_BOUNDARY_PATCH_SHELLING_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_boundary_patch_shelling_3_module.hpp>
#endif

#ifndef _SBL_MODELS_SYSTEM_LABELS_LOOP_SPECIFIER_HPP_
#include <SBL/Models/System_labels_loop_specifier.hpp>
#endif

#ifndef _SBL_MODELS_BICOLOR_INTERFACE_LABELS_LOOP_SPECIFIER_HPP_
#include <SBL/Models/Bicolor_interface_labels_loop_specifier.hpp>
#endif

#ifndef _PACKING_MODULE_HPP_
#include "Packing_module.hpp"
#endif

//List of classes
template <class Traits> 
class T_Space_filling_model_packing_workflow;


/**
   \addPackageComponent{Space_filling_model_packing, T_Space_filling_model_packing_workflow, 
   Generic workflow of \refPackage{Space_filling_model_packing} for reading the command line options of the applications and running the calculations.,  

   This workflow instantiates three loaders and six modules:

    \li T_Space_filling_model_packing_workflow::Annotations_loader : loads the annotations from text files.

    \li T_Space_filling_model_packing_workflow::File_loader : loads the input particles from a given file.

    \li T_Space_filling_model_packing_workflow::Labels_loader: sets the partners'\, mediators' and extras labels.

    \li T_Space_filling_model_packing_workflow::Alpha_complex_module: builds the \eql{\alpha}-complex of the input particles.

    \li T_Space_filling_model_packing_workflow::Structure_classifier_module: classifies the particles following their system's labels.

    \li T_Space_filling_model_packing_workflow::Boundary_module: computes the boundary of the union of a range of particles.

    \li T_Space_filling_model_packing_workflow::Surface_volume_module: computes the surface area and volume of the union of a range of particles.

    \li T_Space_filling_model_packing_workflow::Shelling_patch_module: computes the shelling forest of particles in a binding patch.

    \li T_Space_filling_model_packing_workflow::Packing_module: computes the packing properties of particles in a molecule.


    \tparam Traits Traits class defining the types used in the applications of \refPackage{Space_filling_model_packing} (see T_Space_filling_model_packing_traits).  
   } 
*/
template <class Traits>
class T_Space_filling_model_packing_workflow : public SBL::Modules::Module_based_workflow
{

  //Types

public:

  //! \copydoc T_Space_filling_model_shelling_diagram_surface_encoding_traits::File_loader  
  typedef typename Traits::File_loader                                            File_loader;

  //! \copydoc T_Space_filling_model_shelling_diagram_surface_encoding_traits::Annotations_loader  
  typedef typename Traits::Annotations_loader                                     Annotations_loader;

  //! \copydoc SBL::Modules::T_Module_conjunction
  typedef SBL::Modules::T_Module_conjunction<Annotations_loader, File_loader>     Annotations_and_molecule_module;

  //! \copydoc T_Space_filling_model_shelling_diagram_surface_encoding_traits::Labels_loader  
  typedef typename Traits::Labels_loader                                          Labels_loader;

  //! \copydoc SBL::Modules::T_Alpha_complex_of_molecular_model_module
  typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>         Alpha_complex_module;

  //! \copydoc SBL::Modules::T_Union_of_balls_surface_volume_3_module
  typedef SBL::Modules::T_Union_of_balls_surface_volume_3_module<Traits>          Surface_volume_module;

  //! \copydoc SBL::Modules::T_Module_conjunction
  typedef SBL::Modules::T_Module_conjunction<Labels_loader,
					     Alpha_complex_module>                Labels_and_alpha_complex_module;

  //! \copydoc SBL::Modules::T_Molecular_structure_classifier_module
  typedef SBL::Modules::T_Molecular_structure_classifier_module<Traits>           Structure_classifier_module;

  //! \copydoc SBL::Modules::T_Union_of_balls_boundary_3_module
  typedef SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>                Boundary_module;

  //! \copydoc SBL::Modules::T_Module_conjunction
  typedef SBL::Modules::T_Module_conjunction<Structure_classifier_module,
					     Boundary_module>                     Structure_classifier_and_boundary_module;

  //! \copydoc SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module
  typedef SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<Traits> Shelling_patch_module;

  //! \copydoc SBL::Modules::T_Module_conjunction
  typedef SBL::Modules::T_Module_conjunction<Surface_volume_module,
					     Shelling_patch_module>               Volume_and_shelling_module;

  //! \copydoc SBL::Modules::T_Packing_module
  typedef SBL::Modules::T_Packing_module
  <Traits,
   typename Shelling_patch_module::Ball_shelling_forest,
   typename Surface_volume_module::Union_of_balls_surface_volume_3>               Packing_module;

private:

  //! \copydoc SBL::Modules::Module_based_workflow::Vertex
  typedef typename SBL::Modules::Module_based_workflow::Vertex                    Workflow_vertex;

  //! \copydoc T_Space_filling_model_shelling_diagram_surface_encoding_traits::Particles_builder
  typedef typename Traits::Particles_builder                                      Particles_builder;

  //! \copydoc T_Space_filling_model_shelling_diagram_surface_encoding_traits::Partner_labels_traits
  typedef typename Traits::Partner_labels_traits                                  Partner_labels_traits;

  //! \copydoc T_Space_filling_model_shelling_diagram_surface_encoding_traits::Is_in_patch
  typedef typename Traits::Is_in_patch                                            Is_in_patch;

  //! \copydoc SBL::CSB::T_Molecular_structure_classifier::Particle_handle
  typedef typename Traits::Molecular_structure_classifier::Particle_handle        Particle_handle;

  //! List of particles, used in Set_particles_for_acomplex_of_partner.
  typedef typename std::list<Particle_handle>                                     Particle_handle_list;

  //! Iterator over a list of particles, used in Set_particles_for_acomplex_of_partner.
  typedef typename Particle_handle_list::iterator                                 Particle_handles_iterator;

  //! \cond INTERNAL_PUBLIC_METHODS

  struct Set_particles_for_acomplex_of_partner;

  struct Set_is_in_patch_for_shelling_of_partner;

  //! \endcond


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
  inline T_Space_filling_model_packing_workflow(const std::string& application_name, const std::string& helper);

  //! \endcond

  //! @}
  //! \name Workflow
  //! @{

public:

  //! Starts the workflow by reading the command line options, and pushing on the stack the start vertex.
  inline void start(int argc, char *argv[]);
  
private:

  //! Sets the loaded annotations of the input particles of the alpha-complex.
  static inline void set_annotated_molecule_for_acomplex(SBL::Modules::Module_base& module_in, 
							 SBL::Modules::Module_base& module_out);

  //! Sets the labels classifier and the \eql{\alpha}-complex for the structure classifier.
  static inline void set_labels_and_geometric_model_for_structure_classifier(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  //! Sets the \eql{\alpha}-complex of a partner for the boundary.
  static inline void set_alpha_complex_for_boundary(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  //! Sets the \eql{\alpha}-complex of a partner for the volume.
  static inline void set_alpha_complex_for_volume(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  //! Sets the volume and the shelling forest of the packing module.
  static inline void set_volume_and_shelling_forest_for_packing(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  //! Initializes the workflow by adding loaders, modules, and flows.
  inline void initialize(void);

};//end struct Workflow

//Implementation

//! \cond INTERNAL_PUBLIC_METHODS

//! \brief Module loop iterating over the partners for updating the input of the \eql{\alpha}-complex of one partner.
//! \detail It fills the input particles container of the
//! \eql{\alpha}-complex module, assign the correct label to all the
//! input particles and sets the associated water probe radius for the
//! \eql{\alpha}-complex.
template <class Traits>
struct T_Space_filling_model_packing_workflow<Traits>::
  Set_particles_for_acomplex_of_partner : SBL::Models::T_System_labels_loop_specifier<Alpha_complex_module, Partner_labels_traits>
{
  inline void update_module(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    Structure_classifier_module& classifier_module = (Structure_classifier_module&)module_in;
    Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)module_out;

    alpha_complex_module.get_triangulation().set_added_radius
      (classifier_module.get_classifier().get_model_classifier().get_geometric_model().get_added_radius());

    Particle_handle_list particles;
    classifier_module.get_classifier().get_particles(this->get_system_label(), std::back_inserter(particles));
    for(Particle_handles_iterator it = particles.begin(); it != particles.end(); it++)
      {
	typename Traits::Alpha_complex::Vertex_handle v = alpha_complex_module.get_triangulation().insert(**it);
	v->set_partner_label((*it)->get_partner_label());
      }    
  }
};//end struct Set_particles_for_acomplex_of_partner

//! \brief Module loop iterating over the bicolor interfaces for assigning which patch should be examined in the shelling module.
//! \detail It sets the Is_in_patch predicate of the shelling module
//! such that the first label of the bicolor interface defines the
//! partner containing the patch, and the second label determines the
//! partner interacting with the patch.
template <class Traits>
struct T_Space_filling_model_packing_workflow<Traits>::
  Set_is_in_patch_for_shelling_of_partner : SBL::Models::T_Bicolor_interface_labels_loop_specifier<Shelling_patch_module, Partner_labels_traits>
{ 
  inline void update_module(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    Structure_classifier_and_boundary_module& and_module = (Structure_classifier_and_boundary_module&)module_in;
    Shelling_patch_module& shelling_module = (Shelling_patch_module&)module_out;

    shelling_module.get_is_in_patch() = new Is_in_patch(&and_module.get_conjunction_1()->get_classifier(), 
							this->get_first_partner_label(),
							this->get_second_partner_label());  
    shelling_module.get_boundary() = &and_module.get_conjunction_2()->get_boundary();  
  }

};//end Set_is_in_patch_for_shelling_of_partner

template <class Traits>
T_Space_filling_model_packing_workflow<Traits>::
T_Space_filling_model_packing_workflow(const std::string& application_name, const std::string& helper)
  : m_workflow(application_name)
{
  this->m_workflow.add_helper(helper);

  this->initialize();
}

//! \endcond

template <class Traits>
void
T_Space_filling_model_packing_workflow<Traits>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv);  
  this->m_workflow.start();  
}
  
template <class Traits>
void
T_Space_filling_model_packing_workflow<Traits>::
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
T_Space_filling_model_packing_workflow<Traits>::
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
T_Space_filling_model_packing_workflow<Traits>::
set_alpha_complex_for_boundary(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)module_in;
  Boundary_module& boundary_module = (Boundary_module&)module_out;

  boundary_module.get_alpha_complex() = &alpha_complex_module.get_alpha_complex();
}

template <class Traits>
void
T_Space_filling_model_packing_workflow<Traits>::
set_alpha_complex_for_volume(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)module_in;
  Surface_volume_module& volume_module = (Surface_volume_module&)module_out;

  volume_module.get_alpha_complex() = &alpha_complex_module.get_alpha_complex();
}

template <class Traits>
void
T_Space_filling_model_packing_workflow<Traits>::
set_volume_and_shelling_forest_for_packing(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Volume_and_shelling_module& and_module = (Volume_and_shelling_module&)module_in;
  Packing_module& packing_module = (Packing_module&)module_out;

  packing_module.get_volume() = &and_module.get_conjunction_1()->get_surface_volume();
  packing_module.get_ball_shelling_forest() = &and_module.get_conjunction_2()->get_ball_shelling_forest();
}

template <class Traits>
void
T_Space_filling_model_packing_workflow<Traits>::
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

  Workflow_vertex acomplexp = this->m_workflow.copy_module(acomplex, "Alpha Complex of Partner");
  this->m_workflow.make_module_loop_flow(sclassifier, acomplexp, Set_particles_for_acomplex_of_partner(), "root partners");

  Workflow_vertex boundaryp = this->m_workflow.template register_module<Boundary_module>("Boundary of Partner");
  this->m_workflow.make_module_flow(acomplexp, boundaryp, &set_alpha_complex_for_boundary, "alpha-complex of partner");

  Workflow_vertex classifier_and_boundary = this->m_workflow.template make_conjunction<Structure_classifier_module, Boundary_module>(sclassifier, boundaryp);
    
  Workflow_vertex shellingp = this->m_workflow.template register_module<Shelling_patch_module>("Shelling of Patch at Interface");
  this->m_workflow.make_module_loop_flow(classifier_and_boundary, shellingp, Set_is_in_patch_for_shelling_of_partner(), "boundary and interfaces");

  //volume should be run before shelling for the packing settings: so we put it after the shelling.
  Workflow_vertex volume = this->m_workflow.template register_module<Surface_volume_module>("Surface / Volume");
  this->m_workflow.make_module_flow(acomplex, volume, &set_alpha_complex_for_volume, "alpha-complex");

  Workflow_vertex volume_and_shelling = this->m_workflow.template make_conjunction<Surface_volume_module, Shelling_patch_module>(volume, shellingp);

  Workflow_vertex packingp = this->m_workflow.template register_module<Packing_module>("Packing of Patch at Interface");
  this->m_workflow.make_module_flow(volume_and_shelling, packingp, &set_volume_and_shelling_forest_for_packing, "molecule's volume and ball shelling forest of partner");

  this->m_workflow.set_end_module(volume);
  this->m_workflow.set_end_module(packingp);
}

#endif
