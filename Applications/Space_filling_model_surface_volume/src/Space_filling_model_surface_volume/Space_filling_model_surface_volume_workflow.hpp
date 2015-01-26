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
//                 Sébastien Loriot
// Contact       : sbl-contact@inria.fr
//                
//                
#ifndef _SPACE_FILLING_MODEL_SURFACE_VOLUME_WORKFLOW_HPP_
#define _SPACE_FILLING_MODEL_SURFACE_VOLUME_WORKFLOW_HPP_

/**
   \file Space_filling_model_surface_volume_workflow.hpp

   \brief Generic workflow of \refPackage{Space_filling_model_surface_volume} for reading the command line options of the applications and running the calculations. 
 */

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

//List of classes
template <class Traits, class OutputArchive> 
class T_Space_filling_model_surface_volume_workflow;

/**
   \addPackageComponent{Space_filling_model_surface_volume, T_Space_filling_model_surface_volume_workflow,
   Generic workflow of \refPackage{Space_filling_model_surface_volume} for reading the command line options of the applications and running the calculations.,

  
   \details This workflow instantiates one loader and three modules:
  
   \li T_Space_filling_model_surface_volume_workflow::File_loader : loads the input particles from a given file.
   
   \li T_Space_filling_model_surface_volume_workflow::Alpha_complex_module: computes the \eql{\alpha}-complex of an input set of particles.

    \li T_Space_filling_model_surface_volume_workflow::Boundary_module: computes the boundary of the union of the balls in the input \eql{\alpha}-complex.

    \li T_Space_filling_model_surface_volume_workflow::Surface_volume_module: computes the surface area and the volume defined by the input boundary.

    \tparam Traits Traits class defining the types used in the applications of \refPackage{Space_filling_model_surface_volume} (see T_Space_filling_model_surface_volume_traits).  

    \tparam OutputArchive <a href="http://www.boost.org/doc/libs/1_39_0/libs/serialization/doc/archives.html">Archive</a> concept from the <a href="http://www.boost.org">Boost</a> library\, allowing to switch between a full serialization of the output data with for example the class <a href="http://www.boost.org/doc/libs/1_39_0/boost/archive/xml_oarchive.hpp"> boost::archive::xml_oarchive</a>\, or a hierarchical serialization with the class SBL::IO::T_Hierarchical_serialization_xml_oarchive.  
   
   }
*/
template <class Traits, class OutputArchive>
class T_Space_filling_model_surface_volume_workflow
{

  //Types

public:

  //! \copydoc T_Space_filling_model_surface_volume_traits::Annotations_loader  
  typedef typename Traits::Annotations_loader                                             Annotations_loader;

  //! \copydoc T_Space_filling_model_surface_volume_traits::File_loader  
  typedef typename Traits::File_loader                                                    File_loader;

  //! \copydoc SBL::Modules::T_Module_conjunction
  typedef SBL::Modules::T_Module_conjunction<Annotations_loader, File_loader>             Annotations_and_molecule_module;

  //! \copydoc SBL::Modules::T_Alpha_complex_of_molecular_model_module
  typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>                 Alpha_complex_module;

  //! \copydoc SBL::Modules::T_Union_of_balls_boundary_3_module
  typedef SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>                        Boundary_module;

  //! \copydoc SBL::Modules::T_Union_of_balls_surface_volume_3_module
  typedef SBL::Modules::T_Union_of_balls_surface_volume_3_module<Traits, OutputArchive>   Surface_volume_module;

private:

  //! \copydoc SBL::Modules::Module_based_workflow::Vertex
  typedef typename SBL::Modules::Module_based_workflow::Vertex             Workflow_vertex;

  //! \copydoc T_Space_filling_model_surface_volume_traits::Alpha_complex_input_builder
  typedef typename Traits::Alpha_complex_input_builder                     Alpha_complex_input_builder;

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
  inline T_Space_filling_model_surface_volume_workflow(const std::string& application_name, const std::string& specific_help);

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

  //! Sets the \eql{\alpha}-complex for the boundary module.
  static inline void set_acomplex_for_boundary(SBL::Modules::Module_base& module_in, 
					       SBL::Modules::Module_base& module_out);

  //! Sets the boundary for the surface-volume module.
  static inline void set_boundary_for_volume(SBL::Modules::Module_base& module_in, 
					     SBL::Modules::Module_base& module_out);

  //! Initializes the workflow by adding loaders, modules, and flows.
  inline void initialize(void);

};//end class T_Space_filling_model_surface_volume

//Implementation

//! \cond INTERNAL_PUBLIC_METHODS

template <class Traits, class OutputArchive>
T_Space_filling_model_surface_volume_workflow<Traits, OutputArchive>::
T_Space_filling_model_surface_volume_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name)
{
  this->m_workflow.add_helper("Space_filling_model_surface_volume is an application to compute the surface area and volumes of molecules,\nat atomic or coarse grain resolution. The algorithms used certify that the true results are within the reported intervals.\n" + specific_help);
  
  this->initialize();
}

//! \endcond


template <class Traits, class OutputArchive>
void
T_Space_filling_model_surface_volume_workflow<Traits, OutputArchive>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv);
  this->m_workflow.start();
}

template <class Traits, class OutputArchive>
void
T_Space_filling_model_surface_volume_workflow<Traits, OutputArchive>::
set_annotated_molecule_for_acomplex(SBL::Modules::Module_base& module_in, 
				    SBL::Modules::Module_base& module_out)
{
  Annotations_and_molecule_module& and_module = (Annotations_and_molecule_module&)module_in;
  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)module_out;

  Alpha_complex_input_builder()(*and_module.get_conjunction_2(), alpha_complex_module);
  for(unsigned i = 0; i < alpha_complex_module.get_particles().size(); i++)
    (*and_module.get_conjunction_1())(alpha_complex_module.get_particles()[i]);
}

template <class Traits, class OutputArchive>
void
T_Space_filling_model_surface_volume_workflow<Traits, OutputArchive>::
set_acomplex_for_boundary(SBL::Modules::Module_base& module_in, 
			  SBL::Modules::Module_base& module_out)
{
  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)module_in;
  Boundary_module& boundary_module = (Boundary_module&)module_out;

  boundary_module.get_alpha_complex() = &alpha_complex_module.get_alpha_complex();
}

template <class Traits, class OutputArchive>
void
T_Space_filling_model_surface_volume_workflow<Traits, OutputArchive>::
set_boundary_for_volume(SBL::Modules::Module_base& module_in, 
			SBL::Modules::Module_base& module_out)
{
  Boundary_module& boundary_module = (Boundary_module&)module_in;
  Surface_volume_module& surface_volume_module = (Surface_volume_module&)module_out;
  surface_volume_module.get_boundary() = &boundary_module.get_boundary();
}

template <class Traits, class OutputArchive>
void
T_Space_filling_model_surface_volume_workflow<Traits, OutputArchive>::
initialize(void)
{
  Workflow_vertex annotations_loader = this->m_workflow.template register_loader<Annotations_loader>("Annotations Loader");
  Workflow_vertex mol_loader = this->m_workflow.template register_loader<File_loader>("Molecule File Loader");

  Workflow_vertex annotations_and_mol = this->m_workflow.template make_conjunction<Annotations_loader, File_loader>(annotations_loader, mol_loader);
  
  Workflow_vertex acomplex = this->m_workflow.template register_module<Alpha_complex_module>("Alpha Complex");
  this->m_workflow.make_module_flow(annotations_and_mol, acomplex, &set_annotated_molecule_for_acomplex, "annotated molecule");

  Workflow_vertex acomplex2 = this->m_workflow.template register_module<Alpha_complex_module>("Alpha Complex");
  this->m_workflow.make_module_flow(annotations_and_mol, acomplex2, &set_annotated_molecule_for_acomplex, "annotated molecule");
  
  Workflow_vertex boundary = this->m_workflow.template register_module<Boundary_module>("Boundary");
  this->m_workflow.make_module_flow(acomplex, boundary, &set_acomplex_for_boundary, "alpha-complex");
  
  Workflow_vertex volume = this->m_workflow.template register_module<Surface_volume_module>("Surface / Volume");
  this->m_workflow.make_module_flow(boundary, volume, &set_boundary_for_volume, "boundary");
  
  this->m_workflow.set_end_module(boundary);
  this->m_workflow.set_end_module(volume);
}

#endif
