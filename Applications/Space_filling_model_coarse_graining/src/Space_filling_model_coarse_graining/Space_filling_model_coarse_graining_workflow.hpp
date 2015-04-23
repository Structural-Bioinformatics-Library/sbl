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

   \brief Generic workflow of \sbl_ref_package{Space_filling_model_coarse_graining} for reading the command line options of the applications and running the calculations.

   \author Tom Dreyfus
 */

#define VERSION "0.1047-3.6-Ic-107"

#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif

#ifndef _SBL_MODULES_MODULES_COLLECTION_HPP_
#include <SBL/Modules/Modules_collection.hpp>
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

//List of classes
template <class Traits, class OutputArchive> 
class T_Space_filling_model_coarse_graining_workflow;

/**
   \sbl_add_package_main_class{Space_filling_model_coarse_graining, T_Space_filling_model_coarse_graining_workflow,
   Generic workflow of \sbl_ref_package{Space_filling_model_coarse_graining} for reading the command line options of the applications and running the calculations.,

   \details  This workflow instantiates one loader and six modules:

    \li T_Space_filling_model_coarse_graining_workflow::Molecular_geometric_model_loader : loads the input particles from a file.

    \li T_Space_filling_model_coarse_graining_workflow::Alpha_complex_module: builds the \sbl_eql{\alpha}-complex of the input particles.

    \li T_Space_filling_model_coarse_graining_workflow::Boundary_module: builds the boundary of the union of the input particles.

    \li T_Space_filling_model_coarse_graining_workflow::Surface_volume_module: computes the surface area and the volume of the union of the input particles.

    \li T_Space_filling_model_coarse_graining_workflow::Inner_approximation_module: builds an inner approximation of the input set of particles.

    \li T_Space_filling_model_coarse_graining_workflow::Outer_approximation_module: builds an outer approximation of the input set of particles that is nested to the inner approximation.

    \li T_Space_filling_model_coarse_graining_workflow::Interpolated_approximation_module: builds an interpolated approximation between the inner and outer ones\, that matches the volume of the input set of particles.

    \tparam Traits Traits class defining the types used in the applications of \sbl_ref_package{Space_filling_model_interface} (see T_Space_filling_model_interface_traits).  

    \tparam OutputArchive <a href="http://www.boost.org/doc/libs/1_39_0/libs/serialization/doc/archives.html">Archive</a> concept from the <a href="http://www.boost.org">Boost</a> library\, allowing to switch between a full serialization of the output data with for example the class <a href="http://www.boost.org/doc/libs/1_39_0/boost/archive/xml_oarchive.hpp"> boost::archive::xml_oarchive</a>\, or a hierarchical serialization with the class SBL::IO::T_Hierarchical_serialization_xml_oarchive.  

}
*/
template <class Traits, class OutputArchive = boost::archive::xml_oarchive>
class T_Space_filling_model_coarse_graining_workflow
{

  //Types

public:

  //! \copydoc T_Space_filling_model_coarse_graining_traits::Particle_annotator  
  typedef typename Traits::Particle_annotator                                             Particle_annotator;

  //! \copydoc T_Space_filling_model_coarse_graining_traits::Molecular_geometric_model_loader  
  typedef typename Traits::Molecular_geometric_model_loader                               Molecular_geometric_model_loader;

  //! \copydoc SBL::Modules::T_Alpha_complex_of_molecular_model_module
  typedef SBL::Modules::T_Alpha_complex_of_molecular_model_module<Traits>                 Alpha_complex_module;

  struct Individual_alpha_complex_input
  {
    typename Traits::Molecular_geometric_model_loader* molecule_loader;
    typename Traits::Particle_annotator*               annotator;
    unsigned                                           index;
  };

  class Set_individual_particles_container_for_alpha_complex;

  typedef SBL::Modules::T_Modules_collection<Alpha_complex_module, 
					     Set_individual_particles_container_for_alpha_complex> Alpha_complex_modules_collection;

  //! \copydoc SBL::Modules::T_Union_of_balls_boundary_3_module
  typedef SBL::Modules::T_Union_of_balls_boundary_3_module<Traits>                        Boundary_module;

  class Set_individual_alpha_complex_for_boundary;

  typedef SBL::Modules::T_Modules_collection<Boundary_module, 
					     Set_individual_alpha_complex_for_boundary>   Boundary_modules_collection;

  //! \copydoc SBL::Modules::T_Union_of_balls_surface_volume_3_module
  typedef SBL::Modules::T_Union_of_balls_surface_volume_3_module<Traits, OutputArchive>   Surface_volume_module;

  class Set_individual_boundary_for_volume;

  typedef SBL::Modules::T_Modules_collection<Surface_volume_module, 
					     Set_individual_boundary_for_volume>          Surface_volume_modules_collection;

  //! \copydoc SBL::Modules::T_Space_filling_model_inner_approximation_module
  typedef SBL::Modules::T_Space_filling_model_inner_approximation_module<Traits>          Inner_approximation_module;

  struct Individual_inner_approximation_input
  {
    double                                      volume;
    typename Traits::Union_of_balls_boundary_3* boundary;
    std::string                                 instance_name;
  };

  class Set_individual_boundary_and_volume_for_inner_approximation;

  typedef SBL::Modules::T_Modules_collection<Inner_approximation_module, 
					     Set_individual_boundary_and_volume_for_inner_approximation> Inner_approximation_modules_collection;

  //! \copydoc SBL::Modules::T_Space_filling_model_outer_approximation_module
  typedef SBL::Modules::T_Space_filling_model_outer_approximation_module<Traits>          Outer_approximation_module;

  struct Individual_outer_approximation_input
  {
    std::vector<typename Traits::Alpha_complex::Geom_traits::Sphere_3>inner_approximation;
    typename Traits::Union_of_balls_boundary_3*                       boundary;
    std::string                                                       instance_name;
  };

  class Set_individual_inner_and_boundary_for_outer_approximation;

  typedef SBL::Modules::T_Modules_collection<Outer_approximation_module, 
					     Set_individual_inner_and_boundary_for_outer_approximation> Outer_approximation_modules_collection;

  //! \copydoc SBL::Modules::T_Module_conjunction
  typedef SBL::Modules::T_Module_conjunction<Surface_volume_modules_collection, 
					     Outer_approximation_modules_collection>     Volume_and_outer_module;

  //! \copydoc SBL::Modules::T_Space_filling_model_interpolated_approximation_module
  typedef SBL::Modules::T_Space_filling_model_interpolated_approximation_module<Traits>   Interpolated_approximation_module;

  struct Individual_interpolated_approximation_input
  {
    std::vector<typename Traits::Alpha_complex::Geom_traits::Sphere_3>inner_approximation;
    std::vector<typename Traits::Alpha_complex::Geom_traits::Sphere_3>outer_approximation;
    double                                                            volume;
    std::string                                                       instance_name;
  };

  class Set_individual_volume_and_outer_for_interpolated_approximation;

  typedef SBL::Modules::T_Modules_collection<Interpolated_approximation_module, 
					     Set_individual_volume_and_outer_for_interpolated_approximation> Interpolated_approximation_modules_collection;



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

  Molecular_geometric_model_loader*           m_molecule_loader;
  
  Workflow_vertex                             m_acomplexes_vertex;

  std::string                                 m_loop_name;

  //! \cond INTERNAL_PUBLIC_METHODS

  //! @}
  // \name Constructor
  //! @{

public:

  inline T_Space_filling_model_coarse_graining_workflow(const std::string& application_name, const std::string& specific_help, const std::string& loop_name); 

  //! \endcond

  //! @}
  //! \name Workflow
  //! @{

public:

  //! Starts the workflow by reading the command line options, and pushing on the stack the start vertex.
  inline void start(int argc, char *argv[]);

private :

  //! Sets the \sbl_eql{\alpha}-complex for the boundary module.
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
  

  //! Initializes the modules of the workflow with the loaded data
  inline void initialize(void);

  //! Initializes the workflow by adding loaders, modules, and flows.
  inline void build(void);

  //! @}

};//end Workflow class

//Implementation

//! \cond INTERNAL_PUBLIC_METHODS

template <class Traits, class OutputArchive>
class T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
  Set_individual_particles_container_for_alpha_complex
{
public:
  void operator()(Alpha_complex_module& alpha_complex_module, Individual_alpha_complex_input& individual_input)const
  {
    alpha_complex_module.get_particles() = new typename Alpha_complex_module::Particles_container();
    std::string name = alpha_complex_module.get_instance_name();
    Particles_builder()(*individual_input.molecule_loader, individual_input.index, name, std::back_inserter(*alpha_complex_module.get_particles()));
    alpha_complex_module.set_instance_name(name);
    for(unsigned i = 0; i < alpha_complex_module.get_particles()->size(); i++)
      (*individual_input.annotator)((*alpha_complex_module.get_particles())[i]);
  }
};

template <class Traits, class OutputArchive>
class T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
  Set_individual_alpha_complex_for_boundary
{
public:
  void operator()(Boundary_module& boundary_module, Alpha_complex_module* alpha_complex_module)const
  {
    boundary_module.get_alpha_complex() = &alpha_complex_module->get_alpha_complex();
    boundary_module.set_module_instance_name(alpha_complex_module->get_module_instance_name());
  }
};

template <class Traits, class OutputArchive>
class T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
  Set_individual_boundary_for_volume
{
public:
  void operator()(Surface_volume_module& volume_module, Boundary_module* boundary_module)const
  {
    volume_module.get_boundary() = &boundary_module->get_boundary();
    volume_module.set_module_instance_name(boundary_module->get_module_instance_name());
  }
};

template <class Traits, class OutputArchive>
class T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
  Set_individual_boundary_and_volume_for_inner_approximation
{
public:
  void operator()(Inner_approximation_module& inner_module, Individual_inner_approximation_input& individual_input)const
  {
    inner_module.get_volume() = individual_input.volume;
    inner_module.get_boundary() = individual_input.boundary;
    inner_module.set_module_instance_name(individual_input.instance_name);
  }
};

template <class Traits, class OutputArchive>
class T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
  Set_individual_inner_and_boundary_for_outer_approximation
{
public:
  void operator()(Outer_approximation_module& outer_module, Individual_outer_approximation_input& individual_input)const
  {
    outer_module.get_inner_approximation() = individual_input.inner_approximation;
    outer_module.get_boundary() = individual_input.boundary;
    outer_module.set_module_instance_name(individual_input.instance_name);
  }
};

template <class Traits, class OutputArchive>
class T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
  Set_individual_volume_and_outer_for_interpolated_approximation
{
public:
  void operator()(Interpolated_approximation_module& interpolated_module, Individual_interpolated_approximation_input& individual_input)const
  {
    interpolated_module.get_inner_approximation() = individual_input.inner_approximation;
    interpolated_module.get_outer_approximation() = individual_input.outer_approximation;
    interpolated_module.get_volume() = individual_input.volume;
    interpolated_module.set_module_instance_name(individual_input.instance_name);
  }
};

template <class Traits, class OutputArchive>
T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
T_Space_filling_model_coarse_graining_workflow(const std::string& application_name, const std::string& specific_help, const std::string& loop_name)
  : m_workflow(application_name),
    m_loop_name(loop_name)
{
  this->m_workflow.add_helper("Space_filling_model_coarse_graining is an application to....\n" + specific_help);

  this->build();
}

//! \endcond

template <class Traits, class OutputArchive>
void
T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv);
  this->m_workflow.load(); 
  this->initialize();
  this->m_workflow.start();
}

template <class Traits, class OutputArchive>
void
T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
set_acomplex_for_boundary(SBL::Modules::Module_base& module_in, 
			  SBL::Modules::Module_base& module_out)
{
  Alpha_complex_modules_collection& alpha_complex_modules = (Alpha_complex_modules_collection&)module_in;
  Boundary_modules_collection& boundary_modules = (Boundary_modules_collection&)module_out;

  std::vector<Alpha_complex_module*> inputs;
  for(unsigned i = 0; i < alpha_complex_modules.get_number_of_modules(); i++)
    inputs.push_back(alpha_complex_modules.get_module(i));
  boundary_modules.set_individual_inputs(inputs.begin(), inputs.end());
}

template <class Traits, class OutputArchive>
void
T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
set_boundary_for_volume(SBL::Modules::Module_base& module_in, 
			SBL::Modules::Module_base& module_out)
{
  Boundary_modules_collection& boundary_modules = (Boundary_modules_collection&)module_in;
  Surface_volume_modules_collection& volume_modules = (Surface_volume_modules_collection&)module_out;

  std::vector<Boundary_module*> inputs;
  for(unsigned i = 0; i < boundary_modules.get_number_of_modules(); i++)
    inputs.push_back(boundary_modules.get_module(i));
  volume_modules.set_individual_inputs(inputs.begin(), inputs.end());
}

template <class Traits, class OutputArchive>
void
T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
set_boundary_and_volume_for_inner_approximation(SBL::Modules::Module_base& module_in, 
						SBL::Modules::Module_base& module_out)
{
  Surface_volume_modules_collection& volume_modules = (Surface_volume_modules_collection&)module_in;
  Inner_approximation_modules_collection& inner_modules = (Inner_approximation_modules_collection&)module_out;
  
  std::vector<Individual_inner_approximation_input> inputs;
  for(unsigned i = 0; i < volume_modules.get_number_of_modules(); i++)
    {
      inputs.push_back(Individual_inner_approximation_input());
      inputs.back().instance_name = volume_modules.get_module(i)->get_module_instance_name();
      inputs.back().boundary = volume_modules.get_module(i)->get_boundary();
      if(volume_modules.get_module(i)->get_surface_volume().exact != NULL)
	inputs.back().volume = CGAL::to_double(volume_modules.get_module(i)->get_surface_volume().exact->volume());
      else
	inputs.back().volume = CGAL::to_double(volume_modules.get_module(i)->get_surface_volume().inexact->volume());
    }
  
  inner_modules.set_individual_inputs(inputs.begin(), inputs.end());
}

template <class Traits, class OutputArchive>
void
T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
set_boundary_and_inner_approximation_for_outer_approximation(SBL::Modules::Module_base& module_in, 
							     SBL::Modules::Module_base& module_out)
{
  Inner_approximation_modules_collection& inner_modules = (Inner_approximation_modules_collection&)module_in;
  Outer_approximation_modules_collection& outer_modules = (Outer_approximation_modules_collection&)module_out;

  std::vector<Individual_outer_approximation_input> inputs;
  for(unsigned i = 0; i < inner_modules.get_number_of_modules(); i++)
    {
      inputs.push_back(Individual_outer_approximation_input());
      inputs.back().instance_name = inner_modules.get_module(i)->get_module_instance_name();
      inputs.back().boundary = inner_modules.get_module(i)->get_boundary();
      for(unsigned j = 0; j < inner_modules.get_module(i)->get_selection().size(); j++)
	{
	  inputs.back().inner_approximation.push_back(typename Traits::Alpha_complex::Geom_traits::Sphere_3
						      (typename Traits::Alpha_complex::Geom_traits::Point_3
						       (inner_modules.get_module(i)->get_selection()[j]->get_maximal_sphere().center().x(),
							inner_modules.get_module(i)->get_selection()[j]->get_maximal_sphere().center().y(),
							inner_modules.get_module(i)->get_selection()[j]->get_maximal_sphere().center().z()),
						       inner_modules.get_module(i)->get_selection()[j]->get_maximal_sphere().squared_radius()));
	}
    }
  outer_modules.set_individual_inputs(inputs.begin(), inputs.end());
}

template <class Traits, class OutputArchive>
void
T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
set_volume_inner_and_outer_approximation_for_interpolated_approximation(SBL::Modules::Module_base& module_in, 
									SBL::Modules::Module_base& module_out)
{
  Volume_and_outer_module& and_module = (Volume_and_outer_module&)module_in;
  Interpolated_approximation_modules_collection& interpolated_modules = (Interpolated_approximation_modules_collection&)module_out;

  std::vector<Individual_interpolated_approximation_input> inputs;
  for(unsigned i = 0; i < and_module.get_conjunction_1()->get_number_of_modules(); i++)
    {
      inputs.push_back(Individual_interpolated_approximation_input());
      inputs.back().instance_name = and_module.get_conjunction_1()->get_module(i)->get_module_instance_name();
      if(and_module.get_conjunction_1()->get_module(i)->get_surface_volume().exact != NULL)
	inputs.back().volume = CGAL::to_double(and_module.get_conjunction_1()->get_module(i)->get_surface_volume().exact->volume());
      else
	inputs.back().volume = CGAL::to_double(and_module.get_conjunction_1()->get_module(i)->get_surface_volume().inexact->volume());

      std::copy(and_module.get_conjunction_2()->get_module(i)->get_inner_approximation().begin(),
		and_module.get_conjunction_2()->get_module(i)->get_inner_approximation().end(),
		std::back_inserter(inputs.back().inner_approximation));

      std::copy(and_module.get_conjunction_2()->get_module(i)->get_outer_approximation().begin(),
		and_module.get_conjunction_2()->get_module(i)->get_outer_approximation().end(),
		std::back_inserter(inputs.back().outer_approximation));
    }
  interpolated_modules.set_individual_inputs(inputs.begin(), inputs.end());
}

template <class Traits, class OutputArchive>
void
T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
initialize(void)
{
  Alpha_complex_modules_collection& alpha_complex_modules = (Alpha_complex_modules_collection&)this->m_workflow.get_module(this->m_acomplexes_vertex);
  std::vector<Individual_alpha_complex_input> inputs;
  for(unsigned i = 0; i < this->m_molecule_loader->get_number_of_data(); i++)
    {
      inputs.push_back(Individual_alpha_complex_input());
      inputs.back().molecule_loader = this->m_molecule_loader;
      inputs.back().annotator   = this->m_annotator;
      inputs.back().index       = i;
    }
  alpha_complex_modules.set_individual_inputs(inputs.begin(), inputs.end());
}

template <class Traits, class OutputArchive>
void
T_Space_filling_model_coarse_graining_workflow<Traits, OutputArchive>::
build(void)
{
  this->m_annotator = this->m_workflow.template register_loader<Particle_annotator>("Particle Annotator");
  this->m_molecule_loader = this->m_workflow.template register_loader<Molecular_geometric_model_loader>("Molecular Geometric Model Loader");

  this->m_acomplexes_vertex = this->m_workflow.template register_module<Alpha_complex_modules_collection>("Alpha Complex (" + this->m_loop_name + ")");
  this->m_workflow.set_start_module(this->m_acomplexes_vertex);

  Workflow_vertex boundaries = this->m_workflow.template register_module<Boundary_modules_collection>("Boundary (" + this->m_loop_name + ")");
  this->m_workflow.make_module_flow(this->m_acomplexes_vertex, boundaries, &set_acomplex_for_boundary, "alpha-complex");

  Workflow_vertex volumes = this->m_workflow.template register_module<Surface_volume_modules_collection>("Surface / Volume (" + this->m_loop_name + ")");
  this->m_workflow.make_module_flow(boundaries, volumes, &set_boundary_for_volume, "boundary");

  Workflow_vertex inners = this->m_workflow.template register_module<Inner_approximation_modules_collection>("Inner Approximation (" + this->m_loop_name + ")");
  this->m_workflow.make_module_flow(volumes, inners, &set_boundary_and_volume_for_inner_approximation, "boundary and volume");
  this->m_workflow.set_end_module(inners);
  this->m_workflow.get_module(inners).set_report_mode(std::ios_base::app);

  Workflow_vertex outers = this->m_workflow.template register_module<Outer_approximation_modules_collection>("Outer Approximation (" + this->m_loop_name + ")");
  this->m_workflow.make_optional_module(outers, "outer", "Run the outer approximation");
  this->m_workflow.make_module_flow(inners, outers, &set_boundary_and_inner_approximation_for_outer_approximation, "boundary and inner approximation");
  this->m_workflow.set_end_module(outers);
  this->m_workflow.get_module(outers).set_report_mode(std::ios_base::app);

  Workflow_vertex volume_and_outers = this->m_workflow.template make_conjunction<Surface_volume_modules_collection, Outer_approximation_modules_collection>(volumes, outers);

  Workflow_vertex interpolateds = this->m_workflow.template register_module<Interpolated_approximation_modules_collection>("Interpolated Approximation (" + this->m_loop_name + ")");
  this->m_workflow.make_optional_module(interpolateds, "interpolated", "Run the interpolated approximation");
  this->m_workflow.make_module_flow(volume_and_outers, interpolateds, &set_volume_inner_and_outer_approximation_for_interpolated_approximation, "volume, inner and outer approximations");
  this->m_workflow.set_end_module(interpolateds);
  this->m_workflow.get_module(interpolateds).set_report_mode(std::ios_base::app);
}

#endif
