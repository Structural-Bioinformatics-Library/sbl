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
#ifndef _SPACE_FILLING_MODEL_INTERFACE_FINDER_WORKFLOW_HPP_
#define _SPACE_FILLING_MODEL_INTERFACE_FINDER_WORKFLOW_HPP_

/**
   \file Space_filling_model_interface_finder_workflow.hpp

   \brief Generic workflow of \refPackage{Space_filling_model_interface_finder} for reading the command line options of the applications and running the calculations.

   \author Frederic Cazals and Tom Dreyfus

 */

#define VERSION "0.1047-3.6-Ic-107"

#ifndef _SBL_MODULES_MODULE_BASED_WORKFLOW_HPP_
#include <SBL/Modules/Module_based_workflow.hpp>
#endif

//Modules

#ifndef _SBL_MODULES_BURIED_SURFACE_AREA_WITHOUT_LABEL_MODULE_HPP_
#include <SBL/Modules/Buried_surface_area_without_label_module.hpp>
#endif

#ifndef _SPACE_FILLING_MODEL_INTERFACE_FINDER_MODULE_HPP_
#include "Space_filling_model_interface_finder_module.hpp"
#endif

#ifndef _SBL_MODELS_SYSTEM_PRIMITIVE_LABELS_LOOP_SPECIFIER_HPP_
#include <SBL/Models/System_primitive_labels_loop_specifier.hpp>
#endif


//List of classes
template <class Traits>
class T_Space_filling_model_interface_finder_workflow;

  /**
     \addPackageComponent{Space_filling_model_interface_finder, T_Space_filling_model_interface_finder_workflow, 
     Generic workflow of \refPackage{Space_filling_model_interface_finder} for reading the command line options of the applications and running the calculations.,

   \details This workflow instantiates two loaders and two modules:

   \li T_Space_filling_model_interface_finder_workflow::File_loader : loads the input particles from a given file.
   
   \li T_Space_filling_model_interface_finder_workflow::Labels_loader: sets the partners'\, mediators' and extras labels.

    \li T_Space_filling_model_interface_finder_workflow::BIF_module: computes the Interfaces Graph of the input molecule\, w.r.t the input labels.

    \li T_Space_filling_model_interface_finder_workflow::BSA_module (optional): computes the Buried Surface Area of each input partner.
   

    \tparam Traits Traits class defining the types used in the applications of \refPackage{Space_filling_model_interface_finder} (see T_Space_filling_model_interface_finder_traits).  
     } 
  */
template <class Traits>
class T_Space_filling_model_interface_finder_workflow
{

  //Types

public:

  //! \copydoc T_Space_filling_model_interface_finder_traits::Annotations_loader  
  typedef typename Traits::Annotations_loader                              Annotations_loader;

  //! \copydoc T_Space_filling_model_interface_finder_traits::File_loader  
  typedef typename Traits::File_loader                                     File_loader;

  //! \copydoc SBL::Modules::T_Module_conjunction
  typedef SBL::Modules::T_Module_conjunction<Annotations_loader, File_loader> Annotations_and_molecule_module;

  //! \copydoc T_Space_filling_model_interface_finder_traits::Labels_loader  
  typedef typename Traits::Labels_loader                                   Labels_loader;

  //! \copydoc SBL::Modules::T_Module_conjunction
  typedef SBL::Modules::T_Module_conjunction<Annotations_and_molecule_module,
					     Labels_loader>                Annotations_and_molecule_and_labels_module;

  //! \copydoc T_Space_filling_model_interface_finder_module 
  typedef T_Space_filling_model_interface_finder_module<Traits>            BIF_module;

  //! \copydoc SBL::Modules::T_Buried_surface_area_without_label_module
  typedef SBL::Modules::T_Buried_surface_area_without_label_module<Traits> BSA_module;

private:

  //! \cond INTERNAL_PUBLIC_METHODS
  struct Set_label_identifier_for_BSA;
  //! \endcond

  //! \copydoc SBL::Modules::Module_based_workflow::Vertex
  typedef typename SBL::Modules::Module_based_workflow::Vertex             Workflow_vertex;

  //! \copydoc T_Space_filling_model_interface_finder_traits::Particles_builder
  typedef typename Traits::Particles_builder                               Particles_builder;

  //! \copydoc T_Space_filling_model_interface_finder_traits::Partner_label_traitse
  typedef typename Traits::Partner_label_traits                            Partner_label_traits;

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
  inline T_Space_filling_model_interface_finder_workflow(const std::string& application_name, const std::string& specific_help);

  //! \endcond

  //! @}
  //! \name Workflow
  //! @{

public:

  //! Starts the workflow by reading the command line options, and pushing on the stack the start vertex.
  inline void start(int argc, char *argv[]);

private :

  //! Sets the label identifier of the BIF module.
  static inline void set_annotated_molecule_and_label_identifier(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  //! Sets the label identifier from BIF to BSA module.
  static inline void set_label_identifier_for_BSA(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out);

  //! Initializes the workflow by adding loaders, modules, and flows.
  inline void initialize(void);

  //! @}

};//end class T_Space_filling_model_interface_finder_workflow

//Implementation

//! \cond INTERNAL_PUBLIC_METHODS
//! \brief Module loop specifier for iterating over primitive labels, and setting the input of the BSA_module.
template <class Traits>
struct T_Space_filling_model_interface_finder_workflow<Traits>::
  Set_label_identifier_for_BSA : SBL::Models::T_System_primitive_labels_loop_specifier<BSA_module, typename Traits::Partner_label_traits>
{
  inline void update_module(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
  {
    BIF_module&  bif_module  = (BIF_module&)module_in;
    BSA_module&  bsa_module  = (BSA_module&)module_out;

    bsa_module.get_alpha_complex() = bif_module.get_alpha_complex();
    bsa_module.get_is_in_partner().set_label_identifier(bif_module.get_label_identifier());
    bsa_module.get_is_in_partner().set_identifier(Traits::Partner_label_traits::to_string(this->get_system_label()));
  }
};//end struct Set_label_identifier_for_BSA


template <class Traits>
T_Space_filling_model_interface_finder_workflow<Traits>::
T_Space_filling_model_interface_finder_workflow(const std::string& application_name, const std::string& specific_help)
  : m_workflow(application_name)
{
    this->m_workflow.add_helper(application_name + " is an application to model interfaces within a macro-molecular assembly,\nat atomic or coarse grain resolution. The interface particles are reported,\ntogether with a number of geometric, topological and bio-physical statistics describing the interfaces.\n" + specific_help);

  this->initialize(); 
}
//! \endcond

template <class Traits>
void
T_Space_filling_model_interface_finder_workflow<Traits>::
start(int argc, char *argv[])
{
  this->m_workflow.parse_command_line(argc, argv);  
  this->m_workflow.start();  
}

template <class Traits>
void
T_Space_filling_model_interface_finder_workflow<Traits>::
set_annotated_molecule_and_label_identifier(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  Annotations_and_molecule_and_labels_module& and_module = (Annotations_and_molecule_and_labels_module&)module_in;
  BIF_module&  bif_module  = (BIF_module&)module_out;

  Particles_builder()(and_module.get_conjunction_1()->get_conjunction_2()->get_data().get_model
		      (and_module.get_conjunction_1()->get_conjunction_2()->get_model_number()),
		      std::back_inserter(bif_module.get_particles()));
  bif_module.get_added_radius() = and_module.get_conjunction_1()->get_conjunction_2()->get_radius_of_water_probe();

  for(unsigned i = 0; i < bif_module.get_particles().size(); i++)
    (*and_module.get_conjunction_1()->get_conjunction_1())(bif_module.get_particles()[i]);

  bif_module.get_label_identifier().set_label_classifier(and_module.get_conjunction_2()->get_partner_classifier());
}

template <class Traits>
void
T_Space_filling_model_interface_finder_workflow<Traits>::
set_label_identifier_for_BSA(SBL::Modules::Module_base& module_in, SBL::Modules::Module_base& module_out)
{
  BIF_module&  bif_module  = (BIF_module&)module_in;
  BSA_module&  bsa_module  = (BSA_module&)module_out;

  SBL::CSB::T_Hierarchical_labels_forest<typename Traits::Partner_label_traits> forest;

  std::vector<Label> labels;
  typename SBL::CSB::T_Hierarchical_labels_forest<typename Traits::Partner_label_traits>::Primitive_labels_iterator
    it = forest.primitive_labels_begin();

  BSA_module* next = &bsa_module;
  next->get_is_in_partner().set_identifier(Traits::Partner_label_traits::to_string(*it));
  next->get_alpha_complex() = bif_module.get_alpha_complex();
  next->get_is_in_partner().set_label_identifier(bif_module.get_label_identifier());
  next->set_module_instance_name(Traits::Partner_label_traits::to_string(*it));

  it++;
  for(; it != forest.primitive_labels_end(); it++)
    {
      next = (BSA_module*)next->add_next_module();
      next->get_alpha_complex() = bif_module.get_alpha_complex();
      next->get_is_in_partner().set_label_identifier(bif_module.get_label_identifier());
      next->get_is_in_partner().set_identifier(Traits::Partner_label_traits::to_string(*it));
      next->set_module_instance_name(Traits::Partner_label_traits::to_string(*it));
    }
}

template <class Traits>
void
T_Space_filling_model_interface_finder_workflow<Traits>::
initialize(void)
{
  Workflow_vertex annotations_loader = this->m_workflow.template register_loader<Annotations_loader>("Annotations Loader");
  Workflow_vertex mol_loader = this->m_workflow.template register_loader<File_loader>("Molecule File Loader");

  Workflow_vertex annotations_and_mol = this->m_workflow.template make_conjunction<Annotations_loader, File_loader>(annotations_loader, mol_loader);

  Workflow_vertex labels_loader = this->m_workflow.template register_loader<Labels_loader>("Labels Loader");

  Workflow_vertex annotations_and_mol_and_labels = this->m_workflow.template make_conjunction<Annotations_and_molecule_module, Labels_loader>(annotations_and_mol, labels_loader);

  Workflow_vertex bif = this->m_workflow.template register_module<BIF_module>("BIF");
  this->m_workflow.make_module_flow(annotations_and_mol_and_labels, bif, &set_annotated_molecule_and_label_identifier, "particles, annotations and labels");

  Workflow_vertex bsa = this->m_workflow.template register_module<BSA_module>("BSA");
  this->m_workflow.make_optional_module(bsa, "bsa", "Run BSA calculations");
  this->m_workflow.make_module_flow(bif, bsa, &set_label_identifier_for_BSA, "alpha-complex and partner's labels");
  //  this->m_workflow.make_module_loop_flow(bif, bsa, Set_label_identifier_for_BSA(), "alpha-complex and partner's labels");

  this->m_workflow.set_end_module(bif);
  this->m_workflow.set_end_module(bsa);
}



  // /**
  //  \brief Step 1: Loads the particles from the input file. 

  //  \details This step is accomplished by the <a
  //  HREF="http://esbtl.sourceforge.net/"> ESBTL library</a>, see also
  //  \cite lcb-estbl-10 . Note that this library allows defining highly
  //  parameterized PDB parsers, more or less stringent on the PDB
  //  format.  In particular, it is possible to load all the particles
  //  sharing a label into a C++ container. This step is taken care of by
  //  the class SBL::Models::T_PDB_file_loader.*/
  // inline void step_1_load_particles_from_PDB_file(void);


  // /**
  //  \brief Step 2: Finds the mediated interfaces defined by the primitive labels.

  //  \details This step is accomplished by the class
  //  T_Space_filling_model_interface_finder. For all possible pairs of
  //  different primitive labels, it looks for an existing mediated
  //  interface, counts the number of particles at the interface if any,
  //  and report the interface as an edge in the Interface graph. At the
  //  end of this step, the edges of the Interface graph are sorted in
  //  decreasing number of particles, and the existing mediated
  //  interfaces are reported.*/
  // inline void step_2_find_interfaces(void);

  // /**
  //  \brief Step 3 (optional): Computes the Buried Surface Area for each reported mediated interface. 

  //  \details This step is accomplished using the package
  //  \refPackage{Buried_surface_area}. Since the particles has not
  //  necessarily a predefined primitive label, the class
  //  SBL::CSB::T_Buried_surface_area_without_label is used: it takes as
  //  input a predicate checking that a particle has a given primitive
  //  label.*/
  // inline void step_3_compute_buried_surface_areas(void);
    

#endif
