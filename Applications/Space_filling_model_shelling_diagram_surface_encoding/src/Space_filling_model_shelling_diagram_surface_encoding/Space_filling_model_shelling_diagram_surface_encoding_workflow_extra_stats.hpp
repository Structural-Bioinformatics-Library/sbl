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
#ifndef _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_WORKFLOW_EXTRA_STATS_HPP_
#define _SPACE_FILLING_MODEL_SHELLING_DIAGRAM_SURFACE_ENCODING_WORKFLOW_EXTRA_STATS_HPP_

/**
   \file Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats.hpp

   \brief Generic workflow of \refPackage{Space_filling_model_shelling_diagram_surface_encoding} for reading the command line options of the applications and running the calculations.

   \author Frederic Cazals and Tom Dreyfus

*/

//Modules

#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif

#ifndef _SBL_MODULES_MODULES_COLLECTION_HPP_
#include <SBL/Modules/Modules_collection.hpp>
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

#ifndef _SBL_MODULES_UNION_OF_BALLS_BOUNDARY_PATCH_SHELLING_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_boundary_patch_shelling_3_module.hpp>
#endif

#ifndef _SBL_MODULES_UNION_OF_BALLS_SURFACE_VOLUME_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_surface_volume_3_module.hpp>
#endif

#ifndef _SPACE_FILLING_MODEL_PACKING_MODULE_HPP_
#include "Space_filling_model_packing_module.hpp"
#endif

#ifndef _SBL_SHELLING_STATS_BY_LABEL_MODULE_HPP_
#include "Shelling_stats_by_label_module.hpp"
#endif

#ifndef _SBL_SEMAMS_STATS_MODULE_HPP_
#include "Seams_stats_module.hpp"
#endif


//List of classes
template <class Traits> 
class T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats;


/**
   \addPackageComponent{Space_filling_model_shelling_diagram_surface_encoding, T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats,
   Generic workflow of \refPackage{Space_filling_model_shelling_diagram_surface_encoding} for reading the command line options of the applications and running the calculations.,

   This workflow instantiates two loaders and six modules:

    \li T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats::File_loader : loads the input particles from a given file.

    \li T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats::Labels_loader: sets the partners'\, mediators' and extras labels.

    \li T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats::Alpha_complex_module: builds the \eql{\alpha}-complex of the input particles.

    \li T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats::Structure_classifier_module: classifies the particles following their system's labels.

    \li T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats::Boundary_module: computes the boundary of the union of a range of particles.

    \li T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats::Shelling_patch_module: computes the shelling forest of particles in a binding patch.

    \li T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats::Shelling_stats_by_label_module: reports statistics about the shelling for each label.

    \li T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats::Seams_stats_module: reports statistics about the seams between labeled parts of the partners.

    \tparam Traits Traits class defining the types used in the applications of \refPackage{Space_filling_model_shelling_diagram_surface_encoding} (see T_Space_filling_model_shelling_diagram_surface_encoding_traits).  
   } 
*/
template <class Traits>
class T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats
{

  //Types

public:

  //! \copydoc T_Space_filling_model_shelling_diagram_surface_encoding_traits::File_loader  
  typedef typename Traits::File_loader                                            File_loader;

  //! \copydoc T_Space_filling_model_shelling_diagram_surface_encoding_traits::Annotations_loader  
  typedef typename Traits::Annotations_loader                                     Annotations_loader;

  //! \copydoc SBL::Modules::T_Module_conjunction
  // typedef SBL::Modules::T_Module_conjunction<Annotations_loader, File_loader>     Annotations_and_molecule_module;

  //! \copydoc T_Space_filling_model_shelling_diagram_surface_encoding_traits::Labels_loader  
  typedef typename Traits::Labels_loader                                          Labels_loader;

  //! \copydoc SBL::Modules::T_Alpha_complex_of_molecular_model_module
  typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>         Alpha_complex_module;

  //! \copydoc SBL::Modules::T_Union_of_balls_surface_volume_3_module
  typedef SBL::Modules::T_Union_of_balls_surface_volume_3_module<Traits>          Surface_volume_module;

  //! \copydoc SBL::Modules::T_Module_conjunction
  //typedef SBL::Modules::T_Module_conjunction<Labels_loader,
  //				     Alpha_complex_module>                Labels_and_alpha_complex_module;

  //! \copydoc SBL::Modules::T_Molecular_structure_classifier_module
  typedef SBL::Modules::T_Molecular_structure_classifier_module<Traits>           Structure_classifier_module;

  class Set_individual_particles_container_for_alpha_complex;

  typedef SBL::Modules::T_Modules_collection<Alpha_complex_module,
					     Set_individual_particles_container_for_alpha_complex> Alpha_complex_modules_collection;

  //! \copydoc SBL::Modules::T_Union_of_balls_boundary_3_module
  typedef SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>                Boundary_module;

  class Set_individual_alpha_complex_for_boundary;

  typedef SBL::Modules::T_Modules_collection<Boundary_module,
					     Set_individual_alpha_complex_for_boundary> Boundary_modules_collection;

  //! \copydoc SBL::Modules::T_Module_conjunction
  typedef SBL::Modules::T_Module_conjunction<Structure_classifier_module,
					     Boundary_modules_collection>         Structure_classifier_and_boundary_module;

  //! \copydoc SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module
  typedef SBL::Modules::T_Union_of_balls_boundary_patch_shelling_3_module<Traits> Shelling_patch_module;

  struct Individual_shelling_patch_input
  {
    typename Traits::Union_of_balls_boundary_3*      boundary;
    typename Traits::Molecular_structure_classifier* classifier;
    typename Traits::Partner_labels_traits::Label    first_partner_label;
    typename Traits::Partner_labels_traits::Label    second_partner_label;
  };

  class Set_individual_boundary_for_shelling;

  typedef SBL::Modules::T_Modules_collection<Shelling_patch_module,
					     Set_individual_boundary_for_shelling> Shelling_patch_modules_collection;

  //! \copydoc SBL::Modules::T_Module_conjunction
  typedef SBL::Modules::T_Module_conjunction<Surface_volume_module,
					     Shelling_patch_modules_collection>    Volume_and_shelling_module;
  
  //! \copydoc SBL::Modules::T_Space_filling_model_packing_module
  typedef SBL::Modules::T_Space_filling_model_packing_module
  <Traits,
   typename Shelling_patch_module::Ball_shelling_forest,
   typename Surface_volume_module::Union_of_balls_surface_volume_3>               Packing_module;

  struct Individual_packing_input
  {
    Shelling_patch_module* shelling_module;
  };

  class Set_individual_shelling_for_packing;

  typedef SBL::Modules::T_Modules_collection<Packing_module,
					     Set_individual_shelling_for_packing> Packing_modules_collection;

  //! \copydoc T_Shelling_stats_by_label_module
  typedef SBL::Modules::T_Shelling_stats_by_label_module<Traits>                   Shelling_stats_by_label_module;

  struct Individual_shelling_stats_input
  {
    typename Shelling_patch_module::Ball_shelling_forest*  ball_shelling_forest;
    std::string                                            module_instance_name;
  };

  class Set_individual_input_for_shelling_stats;

  typedef SBL::Modules::T_Modules_collection<Shelling_stats_by_label_module,
					     Set_individual_input_for_shelling_stats> Shelling_stats_by_label_modules_collection;

  //! \copydoc T_Seams_stats_module
  typedef SBL::Modules::T_Seams_stats_module<Traits>                                  Seams_stats_module;

  struct Individual_seams_stats_input
  {
    typename Traits::Union_of_balls_boundary_3*      boundary;
    typename Traits::Molecular_structure_classifier* classifier;
    typename Traits::Partner_labels_traits::Label    first_partner_label;
    typename Traits::Partner_labels_traits::Label    second_partner_label;
  };

  class Set_individual_input_for_seams_stats;

  typedef SBL::Modules::T_Modules_collection<Seams_stats_module,
					     Set_individual_input_for_seams_stats> Seams_stats_modules_collection;

private:

  //! \copydoc SBL::Modules::Module_based_workflow::Vertex
  typedef typename SBL::Modules::Module_based_workflow::Vertex                    Workflow_vertex;

  //! \copydoc T_Space_filling_model_shelling_diagram_surface_encoding_traits::Particles_builder
  typedef typename Traits::Particles_builder                                      Particles_builder;

  //! \copydoc T_Space_filling_model_shelling_diagram_surface_encoding_traits::Partner_labels_traits
  typedef typename Traits::Partner_labels_traits                                  Partner_labels_traits;

  //! \copydoc T_Space_filling_model_shelling_diagram_surface_encoding_traits::Is_in_patch
  typedef typename Traits::Is_in_patch                                            Is_in_patch;

  //! \copydoc SBL::CSB::T_Molecular_structure_classifier::Particle_vertex_handle
  typedef typename Traits::Molecular_structure_classifier::Particle_vertex_handle        Particle_vertex_handle;

  //! List of particles, used in Set_particles_for_acomplex_of_partner.
  typedef typename std::list<Particle_vertex_handle>                                     Particle_vertex_handle_list;

  //! Iterator over a list of particles, used in Set_particles_for_acomplex_of_partner.
  typedef typename Particle_vertex_handle_list::iterator                                 Particle_vertex_handles_iterator;

  //! \cond INTERNAL_PUBLIC_METHODS

  struct Set_particles_for_acomplex_of_partner;

  struct Set_is_in_patch_for_shelling_of_partner;

  //! \endcond


  //! \name Attributes
  //! @{

private:

  //! Instance of the workflow representing this generic application.
  SBL::Modules::Module_based_workflow         m_workflow;

  Annotations_loader*                         m_annotator;

  File_loader*                                m_molecule_loader;

  Labels_loader*                              m_labels_loader;

  Workflow_vertex                             m_alpha_complex_vertex;

  Workflow_vertex                             m_classifier_vertex;

  //! \cond INTERNAL_PUBLIC_METHODS

  //! @}
  // \name Constructor
  //! @{

public:
  
  //! Initializes the workflow by setting the application name, the help, and building the workflow graph.
  inline T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats(const std::string& application_name, const std::string& helper);

  //! \endcond

  //! @}
  //! \name Workflow
  //! @{

public:

  //! Starts the workflow by reading the command line options, and pushing on the stack the start vertex.
  inline void start(int argc, char *argv[]);
  
private:

  //! Sets the loaded annotations of the input particles of the alpha-complex.
  // static inline void set_annotated_molecule_for_acomplex(SBL::Modules::Module_base& module_in, 
  //							 SBL::Modules::Module_base& module_out);

  //! Sets the labels classifier and the \eql{\alpha}-complex for the structure classifier.
  // static inline void set_labels_and_geometric_model_for_structure_classifier(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  static inline void set_geometric_model_for_structure_classifier(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  static inline void set_particles_for_acomplex_of_partner(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  //! Sets the \eql{\alpha}-complex of a partner for the boundary.
  static inline void set_acomplex_for_boundary(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  static inline void set_is_in_patch_for_shelling_of_partner(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  static inline void set_is_in_patch_for_stats_of_seams(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  // Sets the shelling for computing the statistics about the shelling 
  static inline void set_shelling_for_CDR_stats(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

 //! Sets the \sbl_eql{\alpha}-complex of a partner for the volume.
  static inline void set_alpha_complex_for_volume(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  //! Sets the volume and the shelling forest of the packing module.
  static inline void set_volume_and_shelling_forest_for_packing(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  //! Initializes the workflow by adding loaders, modules, and flows.
  inline void initialize(void);

  //! Initializes the workflow by adding loaders, modules, and flows.
  inline void build(void);

};//end class Workflow

//Implementation

//! \cond INTERNAL_PUBLIC_METHODS

template <class Traits>
class T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats<Traits>::
  Set_individual_particles_container_for_alpha_complex
{
public:
  void operator()(Alpha_complex_module& alpha_complex_module, const std::vector<typename Traits::Alpha_complex::Particle_vertex_handle>& particles)const
  {
    alpha_complex_module.get_triangulation().clear();
    alpha_complex_module.get_particles().clear();
    for(unsigned i = 0; i < particles.size(); i++)
      {
	typename Traits::Alpha_complex::Vertex_handle v = alpha_complex_module.get_triangulation().insert(*particles[i]);
	v->set_partner_label(particles[i]->get_partner_label());
      }    
    typename Traits::Partner_labels_traits::Label root = particles[0]->get_partner_label();
    while(Traits::Partner_labels_traits::get_parent_of(root) != root)
      root = Traits::Partner_labels_traits::get_parent_of(root);
    alpha_complex_module.set_module_instance_name(Traits::Partner_labels_traits::to_string(root));
  }
};

template <class Traits>
class T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats<Traits>::
  Set_individual_alpha_complex_for_boundary
{
public:
  void operator()(Boundary_module& boundary_module, typename Traits::Alpha_complex* alpha_complex)const
  {
    boundary_module.get_alpha_complex() = alpha_complex;

    typename Traits::Partner_labels_traits::Label root = alpha_complex->finite_vertices_begin()->get_partner_label();
    while(Traits::Partner_labels_traits::get_parent_of(root) != root)
      root = Traits::Partner_labels_traits::get_parent_of(root);
    boundary_module.set_module_instance_name(Traits::Partner_labels_traits::to_string(root));
  }
};

//! \brief Module loop iterating over the bicolor interfaces for assigning which patch should be examined in the shelling module.
//! \detail It sets the Is_in_patch predicate of the shelling module
//! such that the first label of the bicolor interface defines the
//! partner containing the patch, and the second label determines the
//! partner interacting with the patch.
template <class Traits>
class T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats<Traits>::
  Set_individual_boundary_for_shelling
{
public:
  void operator()(Shelling_patch_module& shelling_module, Individual_shelling_patch_input& individual_input)const
  {
    shelling_module.get_is_in_patch() = new Is_in_patch(individual_input.classifier, 
							individual_input.first_partner_label,
							individual_input.second_partner_label);
    shelling_module.get_boundary() = individual_input.boundary;
    shelling_module.set_module_instance_name(Traits::Partner_labels_traits::to_string(individual_input.first_partner_label) + 
					     Traits::Partner_labels_traits::to_string(individual_input.second_partner_label));
  }
};
  
template <class Traits>
class T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats<Traits>::
  Set_individual_shelling_for_packing
{
public:
  void operator()(Packing_module& packing_module, Individual_packing_input& individual_input)const
  {
    packing_module.get_ball_shelling_forest() = &individual_input.shelling_module->get_ball_shelling_forest();
    packing_module.set_module_instance_name(individual_input.shelling_module->get_module_instance_name());
  }
};
  
template <class Traits>
struct T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats<Traits>::
  Set_individual_input_for_shelling_stats
{ 
  inline void operator()(Shelling_stats_by_label_module& shelling_stats_module, Individual_shelling_stats_input& individual_input)
  {
    shelling_stats_module.get_ball_shelling_forest() = individual_input.ball_shelling_forest;
    shelling_stats_module.set_module_instance_name(individual_input.module_instance_name);
  }
};

template <class Traits>
struct T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats<Traits>::
  Set_individual_input_for_seams_stats
{ 
  inline void operator()(Seams_stats_module& seams_stats_module, Individual_seams_stats_input& individual_input)
  {
    seams_stats_module.get_is_in_patch() = new Is_in_patch(individual_input.classifier, 
							   individual_input.first_partner_label,
							   individual_input.second_partner_label);
    seams_stats_module.get_boundary() = individual_input.boundary;
    seams_stats_module.set_module_instance_name(Traits::Partner_labels_traits::to_string(individual_input.first_partner_label) + 
						Traits::Partner_labels_traits::to_string(individual_input.second_partner_label));
  }
};
  
template <class Traits>
T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats<Traits>::
T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats(const std::string& application_name, const std::string& helper)
  : m_workflow(application_name)
{
  this->m_workflow.add_helper(helper);

  this->initialize();
}

//! \endcond

template <class Traits>
void
T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats<Traits>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv);   
  this->m_workflow.load(); 
  this->initialize();
  this->m_workflow.start(); 
}

/* template <class Traits>
void
T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats<Traits>::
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
*/


/*template <class Traits>
void
T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats<Traits>::
set_labels_and_geometric_model_for_structure_classifier(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Labels_and_alpha_complex_module& and_module = (Labels_and_alpha_complex_module&)module_in;
  Structure_classifier_module& classifier_module = (Structure_classifier_module&)module_out;

  classifier_module.get_partner_classifier() = &and_module.get_conjunction_1()->get_partner_classifier();
  classifier_module.get_mediator_classifier() = &and_module.get_conjunction_1()->get_mediator_classifier();
  classifier_module.get_extra_classifier() = &and_module.get_conjunction_1()->get_extra_classifier();
  classifier_module.get_molecular_model() = &and_module.get_conjunction_2()->get_alpha_complex();
}
*/

template <class Traits>
void
T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats<Traits>::
set_geometric_model_for_structure_classifier(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Alpha_complex_module& acomplex = (Alpha_complex_module&)module_in;
  Structure_classifier_module& classifier_module = (Structure_classifier_module&)module_out;


  classifier_module.get_molecular_model() = &acomplex.get_alpha_complex();
}

template <class Traits>
void T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats<Traits>::
set_particles_for_acomplex_of_partner(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Structure_classifier_module& classifier_module = (Structure_classifier_module&)module_in;
  Alpha_complex_modules_collection& alpha_complex_modules = (Alpha_complex_modules_collection&)module_out;

  alpha_complex_modules.get_template_module()->get_triangulation().set_added_radius
    (classifier_module.get_classifier().get_model_classifier().get_geometric_model().get_added_radius());

  std::list<std::vector<typename Traits::Alpha_complex::Particle_vertex_handle> > all_particles;

  SBL::CSB::T_Hierarchical_labels_forest<typename Traits::Partner_labels_traits> forest;
  for(typename SBL::CSB::T_Hierarchical_labels_forest<typename Traits::Partner_labels_traits>::Root_labels_iterator 
	it = forest.root_labels_begin(); it!= forest.root_labels_end(); it++)
    {
      all_particles.push_back(std::vector<typename Traits::Alpha_complex::Particle_vertex_handle>());
      classifier_module.get_classifier().get_particles(*it, std::back_inserter(all_particles.back()));
    }
  alpha_complex_modules.set_individual_inputs(all_particles.begin(), all_particles.end());
}

template <class Traits>
void
T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats<Traits>::
set_acomplex_for_boundary(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Alpha_complex_modules_collection& alpha_complex_modules = (Alpha_complex_modules_collection&)module_in;
  Boundary_modules_collection& boundary_modules = (Boundary_modules_collection&)module_out;

  std::vector<typename Traits::Alpha_complex*> alpha_complexes;
  for(unsigned i = 0; i < alpha_complex_modules.get_number_of_modules(); i++)
    alpha_complexes.push_back(&alpha_complex_modules.get_module(i)->get_alpha_complex());
  boundary_modules.set_individual_inputs(alpha_complexes.begin(), alpha_complexes.end());
}


template <class Traits>
void T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats<Traits>::
set_is_in_patch_for_shelling_of_partner(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Structure_classifier_and_boundary_module& and_module = (Structure_classifier_and_boundary_module&)module_in;
  Shelling_patch_modules_collection& shelling_modules = (Shelling_patch_modules_collection&)module_out;

  std::list<Individual_shelling_patch_input> individual_inputs;

  for(unsigned i = 0; i < and_module.get_conjunction_2()->get_number_of_modules(); i++)
    for(unsigned j = 0; j < and_module.get_conjunction_2()->get_number_of_modules(); j++)
      if(i != j)
	{
	  individual_inputs.push_back(Individual_shelling_patch_input());
	  individual_inputs.back().boundary = &and_module.get_conjunction_2()->get_module(i)->get_boundary();
	  individual_inputs.back().classifier = &and_module.get_conjunction_1()->get_classifier();

	  typename Traits::Partner_labels_traits::Label root_i = and_module.get_conjunction_2()->get_module(i)->get_boundary().get_alpha_complex().finite_vertices_begin()->get_partner_label();
	  while(Traits::Partner_labels_traits::get_parent_of(root_i) != root_i)
	    root_i = Traits::Partner_labels_traits::get_parent_of(root_i);
	  individual_inputs.back().first_partner_label = root_i;

	  typename Traits::Partner_labels_traits::Label root_j = and_module.get_conjunction_2()->get_module(j)->get_boundary().get_alpha_complex().finite_vertices_begin()->get_partner_label();
	  while(Traits::Partner_labels_traits::get_parent_of(root_j) != root_j)
	    root_j = Traits::Partner_labels_traits::get_parent_of(root_j);
	  individual_inputs.back().second_partner_label = root_j;	    
	}
  shelling_modules.set_individual_inputs(individual_inputs.begin(), individual_inputs.end()); 
}

template <class Traits>
void T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats<Traits>::
set_shelling_for_CDR_stats(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Shelling_patch_modules_collection& shelling_modules = (Shelling_patch_modules_collection&)module_in;
  Shelling_stats_by_label_modules_collection& shelling_stats_modules = (Shelling_stats_by_label_modules_collection&)module_out;

  std::list<Individual_shelling_stats_input> individual_inputs;

  for(unsigned i = 0; i < shelling_modules.get_number_of_modules(); i++)
    {
      individual_inputs.push_back(Individual_shelling_stats_input());
      individual_inputs.back().ball_shelling_forest = &shelling_modules.get_module(i)->get_ball_shelling_forest();
      individual_inputs.back().module_instance_name = shelling_modules.get_module(i)->get_module_instance_name();
    }

  shelling_stats_modules.set_individual_inputs(individual_inputs.begin(), individual_inputs.end()); 
}

template <class Traits>
void T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats<Traits>::
set_is_in_patch_for_stats_of_seams(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Structure_classifier_and_boundary_module& and_module = (Structure_classifier_and_boundary_module&)module_in;
  Seams_stats_modules_collection& seams_stats_modules = (Seams_stats_modules_collection&)module_out;

  std::list<Individual_seams_stats_input> individual_inputs;

  for(unsigned i = 0; i < and_module.get_conjunction_2()->get_number_of_modules(); i++)
    for(unsigned j = 0; j < and_module.get_conjunction_2()->get_number_of_modules(); j++)
      if(i != j)
	{
	  individual_inputs.push_back(Individual_seams_stats_input());
	  individual_inputs.back().boundary = &and_module.get_conjunction_2()->get_module(i)->get_boundary();
	  individual_inputs.back().classifier = &and_module.get_conjunction_1()->get_classifier();

	  typename Traits::Partner_labels_traits::Label root_i = and_module.get_conjunction_2()->get_module(i)->get_boundary().get_alpha_complex().finite_vertices_begin()->get_partner_label();
	  while(Traits::Partner_labels_traits::get_parent_of(root_i) != root_i)
	    root_i = Traits::Partner_labels_traits::get_parent_of(root_i);
	  individual_inputs.back().first_partner_label = root_i;

	  typename Traits::Partner_labels_traits::Label root_j = and_module.get_conjunction_2()->get_module(j)->get_boundary().get_alpha_complex().finite_vertices_begin()->get_partner_label();
	  while(Traits::Partner_labels_traits::get_parent_of(root_j) != root_j)
	    root_j = Traits::Partner_labels_traits::get_parent_of(root_j);
	  individual_inputs.back().second_partner_label = root_j;	    
	}

  seams_stats_modules.set_individual_inputs(individual_inputs.begin(), individual_inputs.end()); 
}

template <class Traits>
void
T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats<Traits>::
set_alpha_complex_for_volume(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)module_in;
  Surface_volume_module& volume_module = (Surface_volume_module&)module_out;

  volume_module.get_alpha_complex() = &alpha_complex_module.get_alpha_complex();
}

template <class Traits>
void
T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats<Traits>::
set_volume_and_shelling_forest_for_packing(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Volume_and_shelling_module& and_module = (Volume_and_shelling_module&)module_in;
  Packing_modules_collection& packing_modules = (Packing_modules_collection&)module_out;

  packing_modules.get_template_module()->get_volume() = &and_module.get_conjunction_1()->get_surface_volume();


  std::list<Individual_packing_input> individual_inputs;
  for(unsigned i = 0; i < and_module.get_conjunction_2()->get_number_of_modules(); i++)
    {
      individual_inputs.push_back(Individual_packing_input());
      individual_inputs.back().shelling_module = and_module.get_conjunction_2()->get_module(i);
    }
  packing_modules.set_individual_inputs(individual_inputs.begin(), individual_inputs.end()); 
}

template <class Traits>
void
T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats<Traits>::
initialize(void)
{
  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)this->m_workflow.get_module(this->m_alpha_complex_vertex);

  alpha_complex_module.get_particles() = new typename Alpha_complex_module::Particles_container();
  Particles_builder()(this->m_molecule_loader->get_data().get_model(this->m_molecule_loader->get_model_number()),
 		      std::back_inserter(*alpha_complex_module.get_particles()));
  for(unsigned i = 0; i < alpha_complex_module.get_particles()->size(); i++)
    (*this->m_annotator)((*alpha_complex_module.get_particles())[i]); 

  Structure_classifier_module& classifier_module = (Structure_classifier_module&)this->m_workflow.get_module(this->m_classifier_vertex);
  classifier_module.get_partner_classifier()  = &this->m_labels_loader->get_partner_classifier();
  classifier_module.get_mediator_classifier() = &this->m_labels_loader->get_mediator_classifier();
  classifier_module.get_extra_classifier()    = &this->m_labels_loader->get_extra_classifier();

}

template <class Traits>
void
T_Space_filling_model_shelling_diagram_surface_encoding_workflow_extra_stats<Traits>::
build(void)
{
  this->m_annotator = this->m_workflow.template register_loader<Annotations_loader>("Annotations Loader");
  this->m_molecule_loader = this->m_workflow.template register_loader<File_loader>("Molecule File Loader");
  this->m_labels_loader = this->m_workflow.template register_loader<Labels_loader>("Labels Loader");

  this->m_alpha_complex_vertex = this->m_workflow.template register_module<Alpha_complex_module>("Alpha Complex");
  this->m_workflow.set_start_module(this->m_alpha_complex_vertex);
  // this->m_workflow.make_module_flow(annotations_and_mol, acomplex, &set_annotated_molecule_for_acomplex, "annotated molecule");

  // Workflow_vertex annotations_and_mol = this->m_workflow.template make_conjunction<Annotations_loader, File_loader>(annotations_loader, mol_loader);
  // Workflow_vertex labels_and_alpha_complex = this->m_workflow.template make_conjunction<Labels_loader, Alpha_complex_module>(labels_loader, acomplex);

  this->m_classifier_vertex = this->m_workflow.template register_module<Structure_classifier_module>("Structure Classifier");  
  this->m_workflow.make_module_flow(this->m_alpha_complex_vertex, this->m_classifier_vertex, &set_geometric_model_for_structure_classifier, "labels and molecular model");
  // this->m_workflow.make_module_flow(this->m_alpha_complex_vertex, this->m_classifier_vertex, &set_labels_and_geometric_model_for_structure_classifier, "labels and molecular model");

  Workflow_vertex acomplexps = this->m_workflow.template register_module<Alpha_complex_modules_collection>("Alpha Complex (loop over root partner labels)");
  this->m_workflow.make_module_flow(this->m_classifier_vertex, acomplexps, &set_particles_for_acomplex_of_partner, "root partners");

  Workflow_vertex boundaryps = this->m_workflow.template register_module<Boundary_modules_collection>("Boundary of Partner (loop over alpha-complexes)");
  this->m_workflow.make_module_flow(acomplexps, boundaryps, &set_acomplex_for_boundary, "alpha-complex of partner");

  Workflow_vertex classifier_and_boundary = this->m_workflow.template make_conjunction<Structure_classifier_module, Boundary_modules_collection>(this->m_classifier_vertex, boundaryps);
    
  Workflow_vertex shellingps = this->m_workflow.template register_module<Shelling_patch_modules_collection>("Shelling of Patch at Interface (loop over pairs of boundaries)");
  this->m_workflow.make_module_flow(classifier_and_boundary, shellingps, &set_is_in_patch_for_shelling_of_partner, "boundary and interfaces");

  Workflow_vertex volume = this->m_workflow.template register_module<Surface_volume_module>("Surface / Volume");
  this->m_workflow.make_module_flow(this->m_alpha_complex_vertex, volume, &set_alpha_complex_for_volume, "alpha-complex");
  
  Workflow_vertex volume_and_shelling = this->m_workflow.template make_conjunction<Surface_volume_module, Shelling_patch_modules_collection>(volume, shellingps);

  Workflow_vertex packingp = this->m_workflow.template register_module<Packing_modules_collection>("Packing of Patch at Interface");
  this->m_workflow.make_module_flow(volume_and_shelling, packingp, &set_volume_and_shelling_forest_for_packing, "molecule's volume and ball shelling forest of partner");

  Workflow_vertex seams_statsp = this->m_workflow.template register_module<Seams_stats_modules_collection>("Seams stats by label");
  this->m_workflow.make_module_flow(classifier_and_boundary, seams_statsp, &set_is_in_patch_for_stats_of_seams, "boundary and interfaces");

  Workflow_vertex shelling_statsp = this->m_workflow.template register_module<Shelling_stats_by_label_modules_collection>("Shelling stats by label");
  this->m_workflow.make_module_flow(shellingps, shelling_statsp, &set_shelling_for_CDR_stats, "Shelling stats by label");

  this->m_workflow.make_optional_module(volume, "volume", "Run computation of the volume of partners (for packing properties)");
  this->m_workflow.make_optional_module(packingp, "packing", "Run computation of packing properties of interface atoms");

  this->m_workflow.set_end_module(shellingps);
  this->m_workflow.set_end_module(volume);
  this->m_workflow.set_end_module(packingp);
  this->m_workflow.set_end_module(seams_statsp);
  this->m_workflow.set_end_module(shelling_statsp);
}

#endif
