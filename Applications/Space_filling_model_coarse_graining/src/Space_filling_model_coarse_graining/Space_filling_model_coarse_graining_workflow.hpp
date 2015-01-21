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
#ifndef _SPACE_FILLING_MODEL_COARSE_GRAINING_WORKFLOW_HPP_
#define _SPACE_FILLING_MODEL_COARSE_GRAINING_WORKFLOW_HPP_

/**
   \file Space_filling_model_coarse_graining_workflow.hpp

   \brief Generic workflow of \refPackage{Space_filling_model_coarse_graining} for reading the command line options of the applications and running the calculations.

   \author Tom Dreyfus
 */

#define VERSION "0.1047-3.6-Ic-107"

#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif

//Modules

#ifndef _SBL_MODULES_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MODULE_HPP_
#include <SBL/Modules/Alpha_complex_of_molecular_model_module.hpp>
#endif

#ifndef _SBL_MODULES_UNION_OF_BALLS_BOUNDARY_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_boundary_3_module.hpp>
#endif

#ifndef _SBL_MODULES_UNION_OF_BALLS_SURFACE_VOLUME_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_surface_volume_3_module.hpp>
#endif

//place outer cover before inner due to incompatibilities in between boost dijstrka and CGAL mesher.
#ifndef _SPACE_FILLING_MODEL_OUTER_APPROXIMATION_MODULE_HPP_
#include "Space_filling_model_outer_approximation_module.hpp"
#endif

#ifndef _SPACE_FILLING_MODEL_INNER_APPROXIMATION_MODULE_HPP_
#include "Space_filling_model_inner_approximation_module.hpp"
#endif

#ifndef _SPACE_FILLING_MODEL_INTERPOLATED_APPROXIMATION_MODULE_HPP_
#include "Space_filling_model_interpolated_approximation_module.hpp"
#endif

// #ifndef _SBL_MODELS_INDEX_LOOP_SPECIFIER_HPP_
// #include <SBL/Models/Index_loop_specifier.hpp>
// #endif

#ifndef _SBL_MODELS_FOR_LOOP_SPECIFIER_HPP_
#include <SBL/Models/For_loop_specifier.hpp>
#endif

//List of classes
template <class Traits, class OutputArchive> 
class T_Space_filling_model_coarse_graining_workflow;

/**
   \addPackageComponent{Space_filling_model_coarse_graining, T_Space_filling_model_coarse_graining_workflow,
   Generic workflow of \refPackage{Space_filling_model_coarse_graining} for reading the command line options of the applications and running the calculations.,

   \details  This workflow instantiates one loader and six modules:

    \li T_Space_filling_model_coarse_graining_workflow::File_loader : loads the input particles from a file.

    \li T_Space_filling_model_coarse_graining_workflow::Alpha_complex_module: builds the \eql{\alpha}-complex of the input particles.

    \li T_Space_filling_model_coarse_graining_workflow::Boundary_module: builds the boundary of the union of the input particles.

    \li T_Space_filling_model_coarse_graining_workflow::Surface_volume_module: computes the surface area and the volume of the union of the input particles.

    \li T_Space_filling_model_coarse_graining_workflow::Inner_approximation_module: builds an inner approximation of the input set of particles.

    \li T_Space_filling_model_coarse_graining_workflow::Outer_approximation_module: builds an outer approximation of the input set of particles that is nested to the inner approximation.

    \li T_Space_filling_model_coarse_graining_workflow::Interpolated_approximation_module: builds an interpolated approximation between the inner and outer ones\, that matches the volume of the input set of particles.

    \tparam Traits Traits class defining the types used in the applications of \refPackage{Space_filling_model_interface} (see T_Space_filling_model_interface_traits).  

    \tparam OutputArchive <a href="http://www.boost.org/doc/libs/1_39_0/libs/serialization/doc/archives.html">Archive</a> concept from the <a href="http://www.boost.org">Boost</a> library\, allowing to switch between a full serialization of the output data with for example the class <a href="http://www.boost.org/doc/libs/1_39_0/boost/archive/xml_oarchive.hpp"> boost::archive::xml_oarchive</a>\, or a hierarchical serialization with the class SBL::IO::T_Hierarchical_serialization_xml_oarchive.  

}
*/
template <class Traits, class OutputArchive>
class T_Space_filling_model_coarse_graining_workflow
{

  //Types

public:

  //! \copydoc T_Space_filling_model_coarse_graining_traits::Annotations_loader  
  typedef typename Traits::Annotations_loader                                             Annotations_loader;

  //! \copydoc T_Space_filling_model_coarse_graining_traits::File_loader  
  typedef typename Traits::File_loader                                                    File_loader;

  // //! \brief Conjunction module enriched with a method to return the number of iterations over the input data.
  // struct Annotations_and_molecule_module : public SBL::Modules::T_Module_conjunction<Annotations_loader, File_loader>  
  // {
  //   inline unsigned get_end_index(void)
  //   {
  //     return this->get_conjunction_2()->get_number_of_data();
  //   }
  // };

  //! \brief Conjunction module enriched with a method to return the number of iterations over the input data.
  typedef SBL::Modules::T_Module_conjunction<Annotations_loader, File_loader>             Annotations_and_molecule_module;

  //! \copydoc SBL::Modules::T_Alpha_complex_of_molecular_model_module
  typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>                 Alpha_complex_module;

  //! \copydoc SBL::Modules::T_Union_of_balls_boundary_3_module
  typedef SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>                        Boundary_module;

  //! \copydoc SBL::Modules::T_Union_of_balls_surface_volume_3_module
  typedef SBL::Modules::T_Union_of_balls_surface_volume_3_module<Traits, OutputArchive>   Surface_volume_module;

  //! \copydoc SBL::Modules::T_Module_conjunction
  typedef SBL::Modules::T_Module_conjunction<Boundary_module, Surface_volume_module>      Boundary_and_volume_module;

  //! \copydoc SBL::Modules::T_Space_filling_model_inner_approximation_module
  typedef SBL::Modules::T_Space_filling_model_inner_approximation_module<Traits>          Inner_approximation_module;

  //! \copydoc SBL::Modules::T_Space_filling_model_outer_approximation_module
  typedef SBL::Modules::T_Space_filling_model_outer_approximation_module<Traits>          Outer_approximation_module;

  //! \copydoc SBL::Modules::T_Module_conjunction
  typedef SBL::Modules::T_Module_conjunction<Surface_volume_module, 
					     Outer_approximation_module>                  Volume_and_outer_module;

  //! \copydoc SBL::Modules::T_Space_filling_model_interpolated_approximation_module
  typedef SBL::Modules::T_Space_filling_model_interpolated_approximation_module<Traits>   Interpolated_approximation_module;

private:

  //! \copydoc SBL::Modules::Module_based_workflow::Vertex
  typedef typename SBL::Modules::Module_based_workflow::Vertex             Workflow_vertex;

  //! \copydoc T_Space_filling_model_surface_volume_traits::Alpha_complex_input_builder
  typedef typename Traits::Alpha_complex_input_builder                     Alpha_complex_input_builder;


  //! \cond INTERNAL_PUBLIC_METHODS

  class Get_begin_iterator;

  class Is_continuing;

  struct Set_particles_for_acomplex;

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

  inline T_Space_filling_model_coarse_graining_workflow(const std::string& application_name, const std::string& specific_help); 

  //! \endcond

  //! @}
  //! \name Workflow
  //! @{

public:

  //! Starts the workflow by reading the command line options, and pushing on the stack the start vertex.
  inline void start(int argc, char *argv[]);

private :

  //! Sets the \eql{\alpha}-complex for the boundary module.
  static inline void set_acomplex_for_boundary(SBL::Modules::Module_base& module_in, 
					       SBL::Modules::Module_base& module_out);

  //! Sets the boundary for the surface-volume module.
  static inline void set_boundary_for_volume(SBL::Modules::Module_base& module_in, 
					     SBL::Modules::Module_base& module_out);

  //! Sets the boundary for the inner approximation module.
  static inline void set_boundary_and_volume_for_inner_approximation(SBL::Modules::Module_base& module_in, 
								     SBL::Modules::Module_base& module_out);

  //! Sets the boundary and the inner approximation for the outer approximation module.
  static inline void set_boundary_and_inner_approximation_for_outer_approximation(SBL::Modules::Module_base& module_in, 
										  SBL::Modules::Module_base& module_out);
  
  //! Sets the inner and outer approximations for the interpolated approximation module.
  static inline void set_volume_inner_and_outer_approximation_for_interpolated_approximation(SBL::Modules::Module_base& module_in, 
											     SBL::Modules::Module_base& module_out);
  
  //! Initializes the workflow by adding loaders, modules, and flows.
  inline void initialize(void);

  //! @}

};//end Workflow class

//Implementation

//! \cond INTERNAL_PUBLIC_METHODS

template <class Traits, class OutputArchive>
class T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
  Get_begin_iterator
{
public:
  inline void operator()(SBL::Modules::Module_base& module, unsigned& index)
  {
    index = 0;
  }
};//end class Get_begin_iterator

template <class Traits, class OutputArchive>
class T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
  Is_continuing
{
public:
  inline bool operator()(SBL::Modules::Module_base& module, const unsigned& index)const
  {
    Annotations_and_molecule_module& and_module = (Annotations_and_molecule_module&)module;
    return index < and_module.get_conjunction_2()->get_number_of_data();
  }
};//end class Is_continuing

//! \brief Loop specifier for setting the input particles of the alpha-complex module.
//! \details It is used when approximations are done independently for several sets of particles within the whole input set of particles.
template <class Traits, class OutputArchive>
struct T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
  Set_particles_for_acomplex : public SBL::Models::T_For_loop_specifier<unsigned, Get_begin_iterator, Is_continuing>
{
  inline void update_module(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    Annotations_and_molecule_module& and_module = (Annotations_and_molecule_module&)module_in;
    Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)module_out;

    Alpha_complex_input_builder()(*and_module.get_conjunction_2(), this->get_iterator(), alpha_complex_module);
    for(unsigned i = 0; i < alpha_complex_module.get_particles().size(); i++)
      (*and_module.get_conjunction_1())(alpha_complex_module.get_particles()[i]);
  }
};//end struct Set_particles_for_acomplex

// //! \brief Loop specifier for setting the input particles of the alpha-complex module.
// //! \details It is used when approximations are done independently for several sets of particles within the whole input set of particles.
// template <class Traits, class OutputArchive>
// struct T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
//   Set_particles_for_acomplex : public SBL::Models::T_Index_loop_specifier<Annotations_and_molecule_module>
// {
//   inline void update_module(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
//   {
//     Annotations_and_molecule_module& and_module = (Annotations_and_molecule_module&)module_in;
//     Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)module_out;

//     Alpha_complex_input_builder()(*and_module.get_conjunction_2(), this->get_index(), alpha_complex_module);
//     for(unsigned i = 0; i < alpha_complex_module.get_particles().size(); i++)
//       (*and_module.get_conjunction_1())(alpha_complex_module.get_particles()[i]);
//   }
// };//end struct Set_particles_for_acomplex

template <class Traits, class OutputArchive>
T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
T_Space_filling_model_coarse_graining_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name)
{
  this->m_workflow.add_helper("Space_filling_model_coarse_graining is an application to....\n" + specific_help);

  this->initialize();
}

//! \endcond

template <class Traits, class OutputArchive>
void
T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv);
  this->m_workflow.start();
}

template <class Traits, class OutputArchive>
void
T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
set_acomplex_for_boundary(SBL::Modules::Module_base& module_in, 
			  SBL::Modules::Module_base& module_out)
{
  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)module_in;
  Boundary_module& boundary_module = (Boundary_module&)module_out;  

  boundary_module.get_alpha_complex() = &alpha_complex_module.get_alpha_complex();
}

template <class Traits, class OutputArchive>
void
T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
set_boundary_for_volume(SBL::Modules::Module_base& module_in, 
			SBL::Modules::Module_base& module_out)
{
  Boundary_module& boundary_module = (Boundary_module&)module_in;
  Surface_volume_module& volume_module = (Surface_volume_module&)module_out;

  volume_module.get_boundary() = &boundary_module.get_boundary();
}

template <class Traits, class OutputArchive>
void
T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
set_boundary_and_volume_for_inner_approximation(SBL::Modules::Module_base& module_in, 
						SBL::Modules::Module_base& module_out)
{
  Boundary_and_volume_module& and_module = (Boundary_and_volume_module&)module_in;
  Inner_approximation_module& inner_module = (Inner_approximation_module&)module_out;
  
  inner_module.get_boundary() = &and_module.get_conjunction_1()->get_boundary();

  if(and_module.get_conjunction_2()->get_surface_volume().exact != NULL)
    inner_module.get_volume() = and_module.get_conjunction_2()->get_surface_volume().exact->volume();
  else
    inner_module.get_volume() = and_module.get_conjunction_2()->get_surface_volume().inexact->volume();
}

template <class Traits, class OutputArchive>
void
T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
set_boundary_and_inner_approximation_for_outer_approximation(SBL::Modules::Module_base& module_in, 
							     SBL::Modules::Module_base& module_out)
{
  Inner_approximation_module& inner_module = (Inner_approximation_module&)module_in;
  Outer_approximation_module& outer_module = (Outer_approximation_module&)module_out;

  outer_module.get_boundary() = inner_module.get_boundary();
  outer_module.get_inner_approximation().clear();
  std::vector<typename Traits::Alpha_complex::Geom_traits::Sphere_3> inner_approximation;
  for(unsigned i = 0; i < inner_module.get_selection().size(); i++)
    outer_module.get_inner_approximation().push_back
      (typename Traits::Alpha_complex::Geom_traits::Sphere_3
       (typename Traits::Alpha_complex::Geom_traits::Point_3(inner_module.get_selection()[i]->get_maximal_sphere().center().x(),
							     inner_module.get_selection()[i]->get_maximal_sphere().center().y(),
							     inner_module.get_selection()[i]->get_maximal_sphere().center().z()),
	inner_module.get_selection()[i]->get_maximal_sphere().squared_radius()));
}

template <class Traits, class OutputArchive>
void
T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
set_volume_inner_and_outer_approximation_for_interpolated_approximation(SBL::Modules::Module_base& module_in, 
									SBL::Modules::Module_base& module_out)
{
  Volume_and_outer_module& and_module = (Volume_and_outer_module&)module_in;
  Interpolated_approximation_module& interpolated_module = (Interpolated_approximation_module&)module_out;

  interpolated_module.get_inner_approximation().clear();
  std::copy(and_module.get_conjunction_2()->get_inner_approximation().begin(),
	    and_module.get_conjunction_2()->get_inner_approximation().end(),
	    std::back_inserter(interpolated_module.get_inner_approximation()));

  interpolated_module.get_outer_approximation().clear();
  std::copy(and_module.get_conjunction_2()->get_outer_approximation().begin(),
	    and_module.get_conjunction_2()->get_outer_approximation().end(),
	    std::back_inserter(interpolated_module.get_outer_approximation()));

  if(and_module.get_conjunction_1()->get_surface_volume().exact != NULL)
    interpolated_module.get_volume() = CGAL::to_double(and_module.get_conjunction_1()->get_surface_volume().exact->volume());
  else
    interpolated_module.get_volume() = CGAL::to_double(and_module.get_conjunction_1()->get_surface_volume().inexact->volume());
}

template <class Traits, class OutputArchive>
void
T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
initialize(void)
{
  Workflow_vertex annotations_loader = this->m_workflow.template register_loader<Annotations_loader>("Annotations Loader");
  Workflow_vertex mol_loader = this->m_workflow.template register_loader<File_loader>("Molecule File Loader");

  Workflow_vertex annotations_and_mol = this->m_workflow.template make_conjunction<Annotations_loader, File_loader>(annotations_loader, mol_loader);

  Workflow_vertex acomplex = this->m_workflow. template register_module<Alpha_complex_module>("Alpha Complex");
  this->m_workflow.make_module_loop_flow(annotations_and_mol, acomplex, Set_particles_for_acomplex(), "set annotated particles");

  Workflow_vertex boundary = this->m_workflow. template register_module<Boundary_module>("Boundary");
  this->m_workflow.make_module_flow(acomplex, boundary, &set_acomplex_for_boundary, "alpha-complex");

  Workflow_vertex volume = this->m_workflow. template register_module<Surface_volume_module>("Surface / Volume");
  this->m_workflow.make_module_flow(boundary, volume, &set_boundary_for_volume, "boundary");

  Workflow_vertex boundary_and_volume = this->m_workflow. template make_conjunction<Boundary_module, Surface_volume_module>(boundary, volume);

  Workflow_vertex inner = this->m_workflow. template register_module<Inner_approximation_module>("Inner Approximation");
  this->m_workflow.make_module_flow(boundary_and_volume, inner, &set_boundary_and_volume_for_inner_approximation, "boundary and volume");
  this->m_workflow.set_end_module(inner);

  Workflow_vertex outer = this->m_workflow. template register_module<Outer_approximation_module>("Outer Approximation");
  this->m_workflow.make_optional_module(outer, "outer", "Run the outer approximation");
  this->m_workflow.make_module_flow(inner, outer, &set_boundary_and_inner_approximation_for_outer_approximation, "boundary and inner approximation");
  this->m_workflow.set_end_module(outer);

  Workflow_vertex volume_and_outer = this->m_workflow. template make_conjunction<Surface_volume_module, Outer_approximation_module>(volume, outer);

  Workflow_vertex interpolated = this->m_workflow. template register_module<Interpolated_approximation_module>("Interpolated Approximation");
  this->m_workflow.make_optional_module(interpolated, "interpolated", "Run the interpolated approximation");
  this->m_workflow.make_module_flow(volume_and_outer, interpolated, &set_volume_inner_and_outer_approximation_for_interpolated_approximation, "volume, inner and outer approximations");
  this->m_workflow.set_end_module(interpolated);
}

#endif
