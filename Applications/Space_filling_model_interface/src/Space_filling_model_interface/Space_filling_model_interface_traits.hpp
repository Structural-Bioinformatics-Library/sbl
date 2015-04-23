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
#ifndef _SPACE_FILLING_MODEL_INTERFACE_TRAITS_HPP_
#define _SPACE_FILLING_MODEL_INTERFACE_TRAITS_HPP_


/**
\file Space_filling_model_interface_traits.hpp

   \brief  Traits class for instantiating the workflow T_Space_filling_model_interface_workflow.

   \author Frederic Cazals and Tom Dreyfus

 */

//Biological models

#ifndef _SBL_MODELS_EXTRA_LABEL_TRAITS_HPP_
#include <SBL/Models/Extra_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_PARTICLE_WITH_SYSTEM_LABEL_TRAITS_HPP_
#include <SBL/Models/Particle_with_system_label_traits.hpp>
#endif

#ifndef _SBL_MODELS_PDB_FILE_LOADER_HPP_
#include <SBL/Models/PDB_file_loader.hpp>
#endif

#ifndef _SBL_MODELS_PRIMITIVE_LABELS_LOADER_HPP_
#include <SBL/Models/Primitive_labels_loader.hpp>
#endif

//Requirements for modules

#ifndef _SBL_CSB_ALPHA_COMPLEX8OF_MOLECULAR_MODEL_HPP_
#include <SBL/CSB/Alpha_complex_of_molecular_model.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_GEOMETRIC_MODEL_CLASSIFIER_FOR_ALPHA_COMPLEX_HPP_
#include <SBL/CSB/Molecular_geometric_model_classifier_for_alpha_complex.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_STRUCTURE_CLASSIFIER_HPP_
#include <SBL/CSB/Molecular_structure_classifier.hpp>
#endif

#ifndef _SBL_CSB_MOLECULAR_INTERFACES_BUILDER_HPP_
#include <SBL/CSB/Molecular_interfaces_builder.hpp>
#endif

//VMD Output for molecular alpha-complex

#ifndef _SBL_IO_ALPHA_COMPLEX_OF_MOLECULAR_MODEL_MOLECULAR_DRAW_HPP_
#include <SBL/IO/Alpha_complex_of_molecular_model_molecular_draw.hpp>
#endif

//List of classes
template <class AnnotationsLoader, class ParticleTraitsBase, class ParticlesBuilder, class PartnerLabelsTraits, class MediatorLabelsTraits>
struct T_Space_filling_model_interface_traits;

/**
   \sbl_add_package_main_class{Space_filling_model_interface, T_Space_filling_model_interface_traits,
   Traits class for instantiating the workflow T_Space_filling_model_interface_workflow.,

   \details The three main features that are parametrized are:

   \li the type of the input particles (atoms or pseudo-atoms\, see
   \sbl_ref_package{ParticleTraits})\, defined by the first template
   argument\,

   \li the way to build the input particles from a collection of atoms
   (in particular when the particles' type is pseudo-atom\, see
   \sbl_ref_package{ParticleTraits})\, defined by the second template
   argument\,

   \li the types of system's labels for the partners and the mediators
   (see \sbl_ref_package{MolecularSystemLabelsTraits})\, defined by the two last
   template arguments.

   Note that the extra labels are always represented using the model
   SBL::Models::Extra_label_traits\, that provides one label for all
   the extra particles.

   \tparam AnnotationLoaders It follows the concept \sbl_ref_package{ParticleAnnotator}.

   \tparam ParticleTraitsBase Traits class defining the type of particles (atoms or pseudo-atoms) following the concept \sbl_ref_package{ParticleTraits}.

   \tparam ParticlesBuilder Functor building the particles to be used in the application from the atoms loaded from a PDB file (see \sbl_ref_package{ParticleTraits} for more details).

   \tparam PartnerLabelsTraits Traits class defining the type of system's labels for the partners following the concept \sbl_ref_package{MolecularSystemLabelsTraits}.

   \tparam MediatorLabelsTraits Traits class defining the type of system's labels for the mediators following the concept \sbl_ref_package{MolecularSystemLabelsTraits}.
 }
*/
template <class AnnotationsLoader, class ParticleTraitsBase, class ParticlesBuilder, class PartnerLabelsTraits, class MediatorLabelsTraits>
struct T_Space_filling_model_interface_traits
{
     
  //! \copydoc SBL::Models::T_PDB_file_loader
  typedef SBL::Models::T_PDB_file_loader
  <typename ParticleTraitsBase::Molecular_system>                                 Molecular_geometric_model_loader;
     
  //! Loader of annotations for the input particles.
  typedef AnnotationsLoader                                                       Annotations_loader;

  //! \brief Functor building the particles to be used in the application from the atoms loaded from a PDB file.
  //! \details See \sbl_ref_package{ParticleTraits} for more details.
  typedef ParticlesBuilder                                                        Particles_builder;

  //! \copydoc SBL::Models::T_Primitive_labels_loader
  typedef SBL::Models::T_Primitive_labels_loader
  <PartnerLabelsTraits, MediatorLabelsTraits>                                     Labels_loader;

  //! \copydoc SBL::Models::T_Particle_with_system_label_traits
  typedef SBL::Models::T_Particle_with_system_label_traits
  <ParticleTraitsBase, PartnerLabelsTraits, MediatorLabelsTraits>                 Particle_traits;

  //! \brief Container for the input particles (atoms or pseudo-atoms).
  //! \details See \sbl_ref_package{ParticleTraits} for more details.
  typedef std::vector<typename Particle_traits::Particle_type>                    Particles_container;

  //! \copydoc SBL::CSB::T_Alpha_complex_of_molecular_model
  typedef SBL::CSB::T_Alpha_complex_of_molecular_model<Particle_traits>           Alpha_complex;

  //! \copydoc SBL::CSB::T_Molecular_geometric_model_classifier_for_alpha_complex
  typedef SBL::CSB::T_Molecular_geometric_model_classifier_for_alpha_complex<Alpha_complex> Molecular_geometric_model_classifier;

  //! \copydoc SBL::CSB::T_Molecular_structure_classifier
  typedef SBL::CSB::T_Molecular_structure_classifier<Particle_traits,
						     Molecular_geometric_model_classifier>  Molecular_structure_classifier;

  //! \copydoc SBL::CSB::T_Molecular_interfaces_builder
  typedef SBL::CSB::T_Molecular_interfaces_builder<Particle_traits, 
						   Molecular_geometric_model_classifier>     Molecular_interfaces_builder;

};//end struct T_Space_filling_model_interface_traits

#endif
