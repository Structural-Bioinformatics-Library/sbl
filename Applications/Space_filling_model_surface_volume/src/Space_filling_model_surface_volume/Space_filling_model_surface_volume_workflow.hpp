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

   \brief Generic workflow of \sbl_ref_package{Space_filling_model_surface_volume} for reading the command line options of the applications and running the calculations. 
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

#ifndef _SBL_MODULES_UNION_OF_BALLS_MESH_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_mesh_3_module.hpp>
#endif

#ifndef _SBL_MODULES_UNION_OF_BALLS_SURFACE_VOLUME_3_MODULE_HPP_
#include <SBL/Modules/Union_of_balls_surface_volume_3_module.hpp>
#endif

#include <boost/archive/xml_oarchive.hpp>

//List of classes
template <class Traits, class OutputArchive> 
class T_Space_filling_model_surface_volume_workflow;

/**
   \sbl_add_package_main_class{Space_filling_model_surface_volume, T_Space_filling_model_surface_volume_workflow,
   Generic workflow of \sbl_ref_package{Space_filling_model_surface_volume} for reading the command line options of the applications and running the calculations.,

  
   \details This workflow instantiates one loader and four modules:
  
   \li T_Space_filling_model_surface_volume_workflow::Molecular_geometry_loader : loads the input particles from a given file.
   
   \li T_Space_filling_model_surface_volume_workflow::Alpha_complex_module: computes the \sbl_eql{\alpha}-complex of an input set of particles.

    \li T_Space_filling_model_surface_volume_workflow::Boundary_module: computes the boundary of the union of the balls in the input \sbl_eql{\alpha}-complex.

    \li T_Space_filling_model_surface_volume_workflow::Sampler_module (optional): computes a sampling of the boundary of the union of the balls.

    \li T_Space_filling_model_surface_volume_workflow::Surface_volume_module: computes the surface area and the volume defined by the input boundary.

    \tparam Traits Traits class defining the types used in the applications of \sbl_ref_package{Space_filling_model_surface_volume} (see T_Space_filling_model_surface_volume_traits).  

    \tparam OutputArchive <a href="http://www.boost.org/doc/libs/1_39_0/libs/serialization/doc/archives.html">Archive</a> concept from the <a href="http://www.boost.org">Boost</a> library\, allowing to switch between a full serialization of the output data with for example the class <a href="http://www.boost.org/doc/libs/1_39_0/boost/archive/xml_oarchive.hpp"> boost::archive::xml_oarchive</a>\, or a main serialization with the class SBL::IO::T_Multiple_archives_serialization_xml_oarchive.  
   
   }
*/
template <class Traits, class OutputArchive = boost::archive::xml_oarchive>
class T_Space_filling_model_surface_volume_workflow
{

  //Types

public:

  //! \copydoc T_Space_filling_model_surface_volume_traits::Particle_annotator  
  typedef typename Traits::Particle_annotator                                             Particle_annotator;

  //! \copydoc T_Space_filling_model_surface_volume_traits::Molecular_geometry_loader  
  typedef typename Traits::Molecular_geometry_loader                               Molecular_geometry_loader;

  //! \copydoc SBL::Modules::T_Alpha_complex_of_molecular_model_module
  typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>                 Alpha_complex_module;

  //! \copydoc SBL::Modules::T_Union_of_balls_boundary_3_module
  typedef SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>                        Boundary_module;

  //! \copydoc SBL::Modules::T_Union_of_balls_boundary_3_module
  typedef SBL::Modules::T_Union_of_balls_mesh_3_module<Traits>                            Sampler_module;

  //! \copydoc SBL::Modules::T_Union_of_balls_surface_volume_3_module
  typedef SBL::Modules::T_Union_of_balls_surface_volume_3_module<Traits, OutputArchive>   Surface_volume_module;

private:

  //! \copydoc SBL::Modules::Module_based_workflow::Vertex
  typedef typename SBL::Modules::Module_based_workflow::Vertex             Workflow_vertex;

  //! \copydoc T_Space_filling_model_surface_volume_traits::Particles_builder
  typedef typename Traits::Particles_builder                     Particles_builder;

  //! \name Attributes
  //! @{

private:

  //! Instance of the workflow representing this generic application.
  SBL::Modules::Module_based_workflow         m_workflow;

  Particle_annotator*                         m_annotator;

  Molecular_geometry_loader*           m_molecule_loader;

  Workflow_vertex                             m_alpha_complex_vertex;

  Workflow_vertex                             m_volume;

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

  //! Sets the \sbl_eql{\alpha}-complex for the boundary module.
  static inline void set_acomplex_for_boundary(Alpha_complex_module* alpha_complex_module, 
					       Boundary_module* boundary_module);

  //! Sets the boundary for the surface-volume module.
  static inline void set_boundary_for_volume(Boundary_module* boundary_module, 
					     Surface_volume_module* surface_volume_module);

  //! Sets the boundary for the sampler module.
  static inline void set_boundary_for_sampler(Boundary_module* boundary_module, 
					      Sampler_module* sampler_module);

  //! During initialization, annotates all the particles
  template <class InputIterator>
  inline void annotate(InputIterator begin, InputIterator end);

  //! Initializes the modules of the workflow with the loaded data
  inline void initialize(void);

  //! Initializes the workflow by adding loaders, modules, and flows.
  inline void build(void);

public:
  
  //! Access to the volume engine :
  inline Surface_volume_module& get_volume_module(void);

  //! Access to the output prefix :
  inline std::string get_output_prefix(void) const;

};//end class T_Space_filling_model_surface_volume

//Implementation

//! \cond INTERNAL_PUBLIC_METHODS

template <class Traits, class OutputArchive>
T_Space_filling_model_surface_volume_workflow<Traits, OutputArchive>::
T_Space_filling_model_surface_volume_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name)
{
  this->m_workflow.add_helper("Space_filling_model_surface_volume is an application to compute the surface area and volumes of molecules,\nat atomic or coarse grain resolution. The algorithms used certify that the true results are within the reported intervals.\n" + specific_help);
  
  this->build();
}

//! \endcond


template <class Traits, class OutputArchive>
void
T_Space_filling_model_surface_volume_workflow<Traits, OutputArchive>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv);  
  this->m_workflow.load(); 
  this->initialize();
  this->m_workflow.start();  
}

template <class Traits, class OutputArchive>
void
T_Space_filling_model_surface_volume_workflow<Traits, OutputArchive>::
set_acomplex_for_boundary(Alpha_complex_module* alpha_complex_module, 
			  Boundary_module* boundary_module)
{
  boundary_module->get_alpha_complex() = &alpha_complex_module->get_alpha_complex();
}

template <class Traits, class OutputArchive>
void
T_Space_filling_model_surface_volume_workflow<Traits, OutputArchive>::
set_boundary_for_volume(Boundary_module* boundary_module, 
			Surface_volume_module* surface_volume_module)
{
  surface_volume_module->get_boundary() = &boundary_module->get_boundary();
}

template <class Traits, class OutputArchive>
void
T_Space_filling_model_surface_volume_workflow<Traits, OutputArchive>::
set_boundary_for_sampler(Boundary_module* boundary_module, 
			Sampler_module* sampler_module)
{
  sampler_module->get_boundary() = &boundary_module->get_boundary();
}

template <class Traits, class OutputArchive>
template <class InputIterator>
void
T_Space_filling_model_surface_volume_workflow<Traits, OutputArchive>::
annotate(InputIterator begin, InputIterator end)
{
  for(InputIterator it = begin; it != end; it++)
    (*this->m_annotator)(*it); 
}

template <class Traits, class OutputArchive>
void
T_Space_filling_model_surface_volume_workflow<Traits, OutputArchive>::
initialize(void)
{
  Alpha_complex_module& alpha_complex_module = (Alpha_complex_module&)this->m_workflow.get_module(this->m_alpha_complex_vertex);

  alpha_complex_module.get_particles() = new typename Alpha_complex_module::Particles_container();
  Particles_builder()(*this->m_molecule_loader, std::back_inserter(*alpha_complex_module.get_particles()));
  this->annotate(alpha_complex_module.get_particles()->begin(), alpha_complex_module.get_particles()->end());
}

template <class Traits, class OutputArchive>
void
T_Space_filling_model_surface_volume_workflow<Traits, OutputArchive>::
build(void)
{
  this->m_annotator = this->m_workflow.template add_loader<Particle_annotator>("Particle Annotator");
  this->m_molecule_loader = this->m_workflow.template add_loader<Molecular_geometry_loader>("Molecular Geometry Loader");
  
  this->m_alpha_complex_vertex = this->m_workflow.template register_module<Alpha_complex_module>("Alpha Complex");
  this->m_workflow.set_start_module(this->m_alpha_complex_vertex);

  Workflow_vertex boundary = this->m_workflow.template register_module<Boundary_module>("Boundary");
  this->m_workflow.make_module_flow(this->m_alpha_complex_vertex, boundary, &set_acomplex_for_boundary, "alpha-complex");
  
  Workflow_vertex sampler = this->m_workflow.template register_module<Sampler_module>("Boundary Sampler");
  this->m_workflow.make_optional_module(sampler, "sampler", "Run the boundary sampler");
  this->m_workflow.make_module_flow(boundary, sampler, &set_boundary_for_sampler, "boundary");
  
  this->m_volume = this->m_workflow.template register_module<Surface_volume_module>("Surface / Volume");
  this->m_workflow.make_module_flow(boundary, this->m_volume, &set_boundary_for_volume, "boundary");
  
  this->m_workflow.set_end_module(this->m_alpha_complex_vertex);
  this->m_workflow.set_end_module(boundary);
  this->m_workflow.set_end_module(sampler);
  this->m_workflow.set_end_module(this->m_volume);
}

template <class Traits, class OutputArchive>
typename T_Space_filling_model_surface_volume_workflow<Traits, OutputArchive>::Surface_volume_module&
T_Space_filling_model_surface_volume_workflow<Traits, OutputArchive>::
get_volume_module(void)
{
  return (Surface_volume_module&)this->m_workflow.get_module(this->m_volume);
}

template <class Traits, class OutputArchive>
std::string
T_Space_filling_model_surface_volume_workflow<Traits, OutputArchive>::
get_output_prefix(void)const
{
  return this->m_workflow.get_output_prefix();
}

#endif
